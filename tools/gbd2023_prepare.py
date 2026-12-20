#!/usr/bin/env python3
"""Offline staging only: python gbd2023_prepare.py --out NEW_FOLDER FILE.zip FILE.csv ...
Inputs are explicit English-language IHME exports. Never scans directories or writes to inputs.
A successful run means that coverage checks were written, not that IHME supplied every cell.
"""
import argparse
import contextlib
import csv
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from functools import lru_cache
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sqlite3
import unicodedata
import zipfile

QUEUES = {
    '1A': 'gbd2023_kidney_cancer.csv', '1B': 'gbd2023_kidney_cancer_risk.csv',
    '2A': 'gbd2023_ckd_elderly.csv', '2B': 'gbd2023_ckd_risks.csv',
    '3A': 'gbd2023_kidney_dysfunction_attr.csv',
}
MAP_YEARS = (1990, 2000, 2023)
YEARS = tuple(range(1990, 2024))
TRIO = ('China', 'India', 'United States of America')
WHO = ('African Region', 'Eastern Mediterranean Region', 'European Region',
       'Region of the Americas', 'South-East Asia Region', 'Western Pacific Region')
REGIONS = ('Andean Latin America', 'Australasia', 'Caribbean', 'Central Asia',
           'Central Europe', 'Central Latin America', 'Central Sub-Saharan Africa',
           'East Asia', 'Eastern Europe', 'Eastern Sub-Saharan Africa',
           'High-income Asia Pacific', 'High-income North America',
           'North Africa and Middle East', 'Oceania', 'South Asia', 'Southeast Asia',
           'Southern Latin America', 'Southern Sub-Saharan Africa', 'Tropical Latin America',
           'Western Europe', 'Western Sub-Saharan Africa')
TEN = ('Global',) + WHO + TRIO
TREND = TEN + REGIONS
# A screening list for the map package, not authoritative metadata. A supplied roster overrides it.
COUNTRIES = tuple(re.split(r'[|\n]', """Afghanistan|Albania|Algeria|American Samoa|Andorra|Angola|Antigua and Barbuda|Argentina|Armenia|Australia|Austria|Azerbaijan
Bahamas|Bahrain|Bangladesh|Barbados|Belarus|Belgium|Belize|Benin|Bermuda|Bhutan|Bolivia|Bosnia and Herzegovina|Botswana|Brazil|Brunei Darussalam|Bulgaria|Burkina Faso|Burundi
Cabo Verde|Cambodia|Cameroon|Canada|Central African Republic|Chad|Chile|China|Colombia|Comoros|Congo|Cook Islands|Costa Rica|Côte d'Ivoire|Croatia|Cuba|Cyprus|Czechia
Democratic People's Republic of Korea|Democratic Republic of the Congo|Denmark|Djibouti|Dominica|Dominican Republic
Ecuador|Egypt|El Salvador|Equatorial Guinea|Eritrea|Estonia|Eswatini|Ethiopia
Fiji|Finland|France
Gabon|Gambia|Georgia|Germany|Ghana|Greece|Greenland|Grenada|Guam|Guatemala|Guinea|Guinea-Bissau|Guyana
Haiti|Honduras|Hungary
Iceland|India|Indonesia|Iran|Iraq|Ireland|Israel|Italy
Jamaica|Japan|Jordan
Kazakhstan|Kenya|Kiribati|Kuwait|Kyrgyzstan
Lao People's Democratic Republic|Latvia|Lebanon|Lesotho|Liberia|Libya|Lithuania|Luxembourg
Madagascar|Malawi|Malaysia|Maldives|Mali|Malta|Marshall Islands|Mauritania|Mauritius|Mexico|Micronesia|Monaco|Mongolia|Montenegro|Morocco|Mozambique|Myanmar
Namibia|Nauru|Nepal|Netherlands|New Zealand|Nicaragua|Niger|Nigeria|Niue|North Macedonia|Northern Mariana Islands|Norway
Oman
Pakistan|Palau|Palestine|Panama|Papua New Guinea|Paraguay|Peru|Philippines|Poland|Portugal|Puerto Rico
Qatar
Republic of Korea|Republic of Moldova|Romania|Russian Federation|Rwanda
Saint Kitts and Nevis|Saint Lucia|Saint Vincent and the Grenadines|Samoa|San Marino|Sao Tome and Principe|Saudi Arabia|Senegal|Serbia|Seychelles|Sierra Leone|Singapore|Slovakia|Slovenia|Solomon Islands|Somalia|South Africa|South Sudan|Spain|Sri Lanka|Sudan|Suriname|Sweden|Switzerland|Syrian Arab Republic
Taiwan|Tajikistan|Thailand|Timor-Leste|Togo|Tokelau|Tonga|Trinidad and Tobago|Tunisia|Türkiye|Turkmenistan|Tuvalu
Uganda|Ukraine|United Arab Emirates|United Kingdom|United Republic of Tanzania|United States of America|United States Virgin Islands|Uruguay|Uzbekistan
Vanuatu|Venezuela|Viet Nam|Yemen|Zambia|Zimbabwe"""))
AGE7 = ('65-69', '70-74', '75-79', '80-84', '85-89', '90-94', '95+')
AGES = AGE7 + ('All ages', 'Age-standardized', '65+', '15-49', '50-64')
METRICS = ('Number', 'Rate', 'Percent')
SEXES = ('Both', 'Male', 'Female')
MEASURES = ('Deaths', 'DALYs', 'Incidence', 'Prevalence', 'YLDs', 'YLLs')
CKD = 'Chronic kidney disease'
CKDS = (CKD,) + tuple(CKD + ' due to ' + s for s in (
    'diabetes mellitus type 1', 'diabetes mellitus type 2', 'hypertension',
    'glomerulonephritis', 'other and unspecified causes'))
KC = 'Kidney cancer'
KD = 'Kidney dysfunction'
CKM = CKDS + ('All causes', 'Cardiovascular diseases', 'Ischemic heart disease',
              'Stroke', 'Peripheral artery disease')
BMI = 'High body-mass index'
R1 = ('Smoking', BMI, 'Occupational exposure to trichloroethylene')
R2 = ('High fasting plasma glucose', 'High systolic blood pressure', BMI,
      'Diet high in sodium', 'Lead exposure', 'High temperature', 'Low temperature')
CAUSES = CKM + (KC, 'Gout')
RISKS = ('',) + tuple(dict.fromkeys(R1 + R2 + (KD,)))
QCAUSE = {'1A': (KC,), '1B': (KC,), '2A': CKDS, '2B': (CKD,), '3A': CKM}
QRISK = {'1A': ('',), '2A': ('',), '1B': R1, '2B': R2, '3A': (KD,)}
QMEASURE = {'1A': MEASURES[:3], '2A': MEASURES, '1B': MEASURES[:2],
            '2B': MEASURES[:2], '3A': MEASURES[:2] + MEASURES[4:]}
HEADERS = {
    'location': ('location', 'location_name'), 'sex': ('sex', 'sex_name'),
    'metric': ('metric', 'metric_name'), 'measure': ('measure', 'measure_name'),
    'age': ('age', 'age_name', 'age_group_name', 'age_group'),
    'cause': ('cause', 'cause_name'), 'year': ('year', 'year_id'),
    'risk': ('rei', 'rei_name', 'risk', 'risk_name', 'risk_factor', 'risk_factor_name'),
    'val': ('val', 'value', 'mean'), 'lower': ('lower', 'lower_ui', 'lower_95'),
    'upper': ('upper', 'upper_ui', 'upper_95'),
}
ID_FIELDS = ('location_id', 'sex_id', 'measure_id', 'metric_id', 'age_id', 'age_group_id',
             'cause_id', 'rei_id', 'risk_id', 'risk_factor_id')
NA = ('', 'na', 'n/a', 'null', 'nan')
SEP = '\x1f'


@lru_cache(8192)
def norm(s):
    t = unicodedata.normalize('NFKD', s.casefold()).replace('&', 'and')
    return re.sub(r'[^a-z0-9+]', '', t)


def names(values):
    return {norm(v): v for v in values}


def location_lookup(countries):
    table = names(TREND + countries)
    for label in WHO:
        for v in (label, 'WHO ' + label, label + ' (WHO)', 'WHO region: ' + label):
            table[norm(v)] = label
    aliases = {
        'Global': ('World',), TRIO[-1]: ('United States', 'USA'),
        'African Region': ('WHO Africa Region', 'Africa Region (WHO)', 'WHO African region (AFRO)'),
        'South-East Asia Region': ('WHO South East Asia',),
        'Region of the Americas': ('WHO Americas Region', 'WHO Region of Americas'),
        'North Africa and Middle East': ('North Africa and the Middle East',),
        'High-income Asia Pacific': ('High-income Asia-Pacific',),
        'Cabo Verde': ('Cape Verde',), 'Czechia': ('Czech Republic',),
        'United Republic of Tanzania': ('Tanzania',), 'United States Virgin Islands': ('Virgin Islands, U.S.', 'US Virgin Islands'),
        'Taiwan': ('Taiwan (Province of China)', 'Taiwan, Province of China', 'Taiwan (China)', 'China, Taiwan Province of China'),
        'Micronesia': ('Micronesia (Federated States of)', 'Federated States of Micronesia'),
        'Türkiye': ('Turkey',), 'Eswatini': ('Swaziland',), 'Viet Nam': ('Vietnam',),
        'Iran': ('Iran (Islamic Republic of)', 'Islamic Republic of Iran'),
        'Venezuela': ('Venezuela (Bolivarian Republic of)',), 'Bolivia': ('Bolivia (Plurinational State of)',),
        'Palestine': ('State of Palestine', 'Occupied Palestinian Territory'),
        'Democratic Republic of the Congo': ('DR Congo', 'Democratic Republic of Congo'),
        'Congo': ('Republic of the Congo',), 'Brunei Darussalam': ('Brunei',),
        'Bahamas': ('The Bahamas',), 'Gambia': ('The Gambia',), 'Russian Federation': ('Russia',),
        'Republic of Korea': ('South Korea',), 'Republic of Moldova': ('Moldova',),
        'Syrian Arab Republic': ('Syria',), "Lao People's Democratic Republic": ('Laos',),
        'North Macedonia': ('The former Yugoslav Republic of Macedonia', 'Macedonia'),
    }
    for target, alternatives in aliases.items():
        if target in TREND or target in countries:
            for spelling in alternatives:
                table[norm(spelling)] = target
    return table


CAUSE = names(CAUSES)
CAUSE.update({norm('Chronic kidney disease due to type ' + str(t) + ' diabetes mellitus'): CKDS[t] for t in (1, 2)})
CAUSE.update({norm('Peripheral arterial disease'): 'Peripheral artery disease',
              norm('Lower extremity peripheral arterial disease'): 'Peripheral artery disease',
              norm('Lower extremity peripheral artery disease'): 'Peripheral artery disease',
              norm('Ischaemic heart disease'): 'Ischemic heart disease'})
RISK = names(RISKS)
RISK.update({norm('High BMI'): BMI, norm('High sodium intake'): 'Diet high in sodium'})
SEX = names(SEXES)
SEX.update({'bothsexes': 'Both', 'males': 'Male', 'females': 'Female'})
MEASURE = names(MEASURES)
METRIC = names(METRICS)
METRIC['percentage'] = 'Percent'


@lru_cache(1024)
def age_label(raw):
    # Keep range punctuation for matching. A bare age ID must never masquerade as a range.
    v = re.sub(r'\b(years?|yrs?|old)\b', '', raw.lower()).strip()
    v = re.sub(r'\s+', '', v.translate(str.maketrans('–—‑−', '----'))).replace('to', '-')
    if v in AGE7 + ('65+', '15-49', '50-64'):
        return v
    return {'age-standardized': 'Age-standardized', 'agestandardized': 'Age-standardized',
            'age-standardised': 'Age-standardized', 'allages': 'All ages', 'all': 'All ages',
            '95plus': '95+', '65plus': '65+', '95andolder': '95+', '65andolder': '65+'}.get(v)


@lru_cache(128)
def measure_label(raw):
    x = norm(raw)
    for name in ('DALYs', 'YLLs', 'YLDs'):
        if x.startswith(name.lower()):
            return name
    return MEASURE.get(x)


def header(raw):
    labels = [s.strip().lstrip('\ufeff') for s in raw]
    h = [re.sub('[^a-z0-9]+', '_', s.casefold()).strip('_') for s in labels]
    if not all(h) or len(set(h)) != len(h) or any(x.startswith('stage_') for x in h):
        raise ValueError('blank, repeated or reserved column name')
    idx = {k: next((h.index(t) for t in opts if t in h), -1) for k, opts in HEADERS.items()}
    missing = [k for k, i in idx.items() if i < 0 and k not in ('risk', 'lower', 'upper')]
    if idx['risk'] < 0 and any(x in h for x in ('rei_id', 'risk_id', 'risk_factor_id')):
        missing.append('risk_name')
    if missing:
        raise ValueError('names required: ' + ','.join(missing))
    return labels, h, idx


class Skip(Exception):
    pass


def classify(row, idx, locs):
    y = row[idx['year']].strip()
    if not y.isdigit() or len(y) != 4 or not 1990 <= int(y) <= 2023:
        raise Skip('year', y)
    year = int(y)
    loc = locs.get(norm(row[idx['location']]))
    if not loc:
        raise Skip('unrecognized_location', row[idx['location']])
    cause = CAUSE.get(norm(row[idx['cause']]))
    if not cause:
        raise Skip('cause', row[idx['cause']])
    raw_risk = row[idx['risk']].strip() if idx['risk'] >= 0 else ''
    risk = RISK.get(norm(raw_risk))
    if raw_risk and not risk:
        raise Skip('risk', raw_risk)
    if not risk and cause == KC:
        q = '1A'
    elif not risk and cause in CKDS:
        q = '2A'
    elif cause == KC and risk in R1:
        q = '1B'
    elif cause == CKD and risk in R2:
        q = '2B'
    elif risk == KD and cause in CKM + ('Gout',):
        q = '3A'
    else:
        raise Skip('cause_risk_pair', cause + ' / ' + risk)
    if (q.endswith('B') and loc not in TEN) or (loc not in TREND and year not in MAP_YEARS):
        raise Skip('location_year_out_of_scope', q)
    age = age_label(row[idx['age']])
    if not (age in AGE7 or (age == '65+' and q.endswith('B'))
            or (q == '2A' and age in ('15-49', '50-64'))
            or (q == '3A' and age in ('All ages', 'Age-standardized'))):
        raise Skip('age', q + ' ' + row[idx['age']])
    sex = SEX.get(norm(row[idx['sex']]))
    metric = METRIC.get(norm(row[idx['metric']]))
    measure = measure_label(row[idx['measure']])
    if not sex:
        raise Skip('sex', row[idx['sex']])
    if not metric or (metric == 'Percent' and q != '3A'):
        raise Skip('metric', q + ' ' + row[idx['metric']])
    if measure not in QMEASURE[q]:
        raise Skip('measure', q + ' ' + row[idx['measure']])
    if age == 'Age-standardized' and metric == 'Number':
        raise Skip('age_standardized_number_not_applicable', q)
    for k in ('val', 'lower', 'upper'):
        if idx[k] < 0:
            continue
        s = row[idx[k]].strip()
        if k != 'val' and s.casefold() in NA:
            continue
        try:
            if not math.isfinite(float(s)):
                raise ValueError()
        except ValueError:
            raise Skip('invalid_' + k, s[:60]) from None
    return (q, loc, year, age, sex, measure, metric, cause, risk)


DIMS = ('queue', 'location', 'year', 'age', 'sex', 'measure', 'metric', 'cause', 'risk')


class Keys:
    """Small collision-free integers speed up de-duplication across large IHME files."""
    def __init__(self, countries):
        self.dims = (tuple(QUEUES), tuple(dict.fromkeys(TREND + countries)), YEARS,
                     AGES, SEXES, MEASURES, METRICS, CAUSES, RISKS)
        self.maps = [{v: i for i, v in enumerate(a)} for a in self.dims]
        self.bases = tuple(len(d) for d in self.dims)

    def pack(self, key):
        n = 0
        for m, b, x in zip(self.maps, self.bases, key):
            n = n * b + m[x]
        return n

    def unpack(self, n):
        out = []
        for d, b in zip(reversed(self.dims), reversed(self.bases)):
            n, rem = divmod(n, b)
            out.append(d[rem])
        return out[::-1]


def canonical_values(row, schema):
    _, h, idx = schema
    out = {}
    for k in ('val', 'lower', 'upper'):
        if idx[k] >= 0 and row[idx[k]].strip().casefold() not in NA:
            out[k] = Decimal(row[idx[k]].strip())
    for name in ID_FIELDS:
        if name in h:
            x = row[h.index(name)].strip()
            if x.casefold() in NA:
                continue
            field = {'age_group_id': 'age_id', 'risk_id': 'rei_id', 'risk_factor_id': 'rei_id'}.get(name, name)
            out[field] = int(x) if x.isdigit() else x
    return out


def ingest(db, stream, sid, schemas, counts, skips, locs, keys):
    r = csv.reader(stream, strict=True)
    schema = schemas[sid] = header(next(r, []))
    labels, h, idx = schema
    counts['has_ids'] = int(any(x in h for x in ID_FIELDS))
    counts['has_ui_fields'] = int(idx['lower'] >= 0 and idx['upper'] >= 0)
    risk_ident = [h.index(s) for s in ('rei_id', 'risk_id', 'risk_factor_id') if s in h]
    pop_id = h.index('population_group_id') if 'population_group_id' in h else -1
    pop_name = next((h.index(x) for x in ('population_group_name','population_group') if x in h), -1)
    insert = db.cursor()
    for n, row in enumerate(r, 2):
        if not row:
            continue
        counts['seen'] += 1
        try:
            if len(row) != len(h) or any(SEP in s for s in row):
                raise Skip('malformed_record', 'expected ' + str(len(h)) + ' columns')
            if pop_id >= 0 and row[pop_id].strip() != '1':
                raise Skip('non_all_population_id', row[pop_id])
            if pop_name >= 0 and norm(row[pop_name]) not in ('allpopulation','allpopulations'):
                raise Skip('non_all_population', row[pop_name])
            if risk_ident and not row[idx['risk']].strip() and any(row[i].strip() not in ('', '0') for i in risk_ident):
                raise Skip('blank_risk_name_with_id', '')
            k = classify(row, idx, locs)
        except Skip as e:
            counts['excluded'] += 1
            reason, detail = e.args
            skips[reason, str(detail)[:140]] += 1
            continue
        counts['matched_' + k[0]] += 1
        code = keys.pack(k)
        payload = SEP.join(row)
        insert.execute('INSERT OR IGNORE INTO data VALUES(?,?,?,?,0)', (code, sid, n, payload))
        if insert.rowcount:
            counts['new_keys'] += 1
            continue
        osid, on, old, bad = db.execute('SELECT sid,n,body,bad FROM data WHERE k=?', (code,)).fetchone()
        before = canonical_values(old.split(SEP), schemas[osid])
        current = canonical_values(row, schema)
        different = [s for s in current if s in before and current[s] != before[s]]
        if not different and not (set(before) <= set(current) or set(current) <= set(before)):
            different = ['non_overlapping_fields']
        if different or bad:
            counts['quarantined_occurrences'] += 1
            if not bad:
                db.execute('UPDATE data SET bad=1 WHERE k=?', (code,))
                db.execute('INSERT INTO conflicting VALUES(?,?,?,?,?)', (code, osid, on, old, 'first_observation'))
            db.execute('INSERT INTO conflicting VALUES(?,?,?,?,?)',
                       (code, sid, n, payload, '|'.join(different) or 'previous_conflict'))
        else:
            counts['duplicate_keys'] += 1
            if len(current) > len(before):
                db.execute('UPDATE data SET sid=?,n=?,body=? WHERE k=?', (sid, n, payload, code))


def source_digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def csvout(stack, path, columns):
    w = csv.writer(stack.enter_context(path.open('x', encoding='utf-8-sig', newline='')))
    w.writerow(columns)
    return w


def input_sources(path):
    if path.suffix.lower() == '.csv':
        yield '', lambda: path.open('rb')
    else:
        with zipfile.ZipFile(path) as arc:
            for item in arc.infolist():
                name = item.filename.replace('\\', '/')
                if (not item.is_dir() and name.lower().endswith('.csv')
                        and '__MACOSX/' not in name and not name.split('/')[-1].startswith('._')):
                    yield name, lambda i=item: arc.open(i, 'r')


def process_sources(db, paths, locs, keys, schemas, stack, out):
    stats = []
    skips_file = csvout(stack, out / 'excluded.csv', ('source_id', 'reason', 'detail', 'records'))
    for path in paths:
        start = len(stats)
        sha = source_digest(path)
        try:
            for name, opener in input_sources(path):
                sid = len(stats) + 1
                stat = dict(source_id=sid, path=str(path), member=name, sha256=sha,
                            status='reading', release='not_confirmed', detail='')
                stats.append(stat)
                counts, skips = Counter(), Counter()
                try:
                    rel = set(re.findall(r'(?i)GBD[ _.-]*(20\d{2})', path.name + ' ' + name))
                    if rel - {'2023'}:
                        raise ValueError('GBD release in file name is not 2023')
                    if rel:
                        stat['release'] = '2023_in_filename'
                    db.execute('BEGIN')
                    with opener() as f, io.TextIOWrapper(f, encoding='utf-8-sig', newline='') as stream:
                        ingest(db, stream, sid, schemas, counts, skips, locs, keys)
                    db.commit()
                    stat.update(counts)
                    stat['status'] = 'processed' if counts['seen'] else 'empty'
                    for (reason, detail), num in sorted(skips.items()):
                        skips_file.writerow([sid, reason, detail, num])
                except (ValueError, csv.Error, zipfile.BadZipFile, RuntimeError, EOFError, InvalidOperation) as e:
                    db.rollback()
                    schemas.pop(sid, None)
                    stat.update(status='rejected', detail=str(e)[:300])
                print('source', sid, stat['status'], counts['seen'], stat['detail'], flush=True)
            if len(stats) == start:
                raise ValueError('no CSV members')
        except (zipfile.BadZipFile, ValueError, EOFError) as e:
            stats.append(dict(source_id=len(stats) + 1, path=str(path), member='', sha256=sha,
                              status='rejected', release='not_confirmed', detail=str(e)[:300]))
    fields = list(dict.fromkeys(k for s in stats for k in s))
    manifest = csvout(stack, out / 'sources.csv', fields)
    for s in stats:
        manifest.writerow([s.get(k, 0) for k in fields])
    return stats


def row_type(q, age, cause):
    if (q == '2A' and age in ('15-49', '50-64')) or cause == 'Gout':
        return 'optional'
    if age == '65+':
        return 'aggregate'
    return 'main'


def coverage(wdir, stack, counts, dims, countries, problems):
    cov = csvout(stack, wdir / 'coverage.csv',
                 ('queue', 'scope', 'location', 'year', 'requested_grid_ceiling', 'observed_core',
                  'gap_to_ceiling', 'requested_65plus_alternative', 'observed_65plus',
                  'optional_rows', 'conflicted_keys', 'coverage'))
    freq = csvout(stack, wdir / 'dimensions.csv', ('queue', 'field', 'value', 'retained', 'requirement'))
    summary = {}
    for q in QUEUES:
        is_b = q.endswith('B')
        metrics = METRICS if q == '3A' else METRICS[:2]
        required_age = AGE7 + (('All ages', 'Age-standardized') if q == '3A' else ())
        base = len(QCAUSE[q]) * len(QRISK[q]) * len(QMEASURE[q]) * len(SEXES)
        upper = base * (len(required_age) * len(metrics) - int(q == '3A'))
        alternative = base * len(metrics) if is_b else 0
        total = Counter()
        for loc in (TEN if is_b else tuple(dict.fromkeys(TREND + countries))):
            for y in YEARS if loc in TREND else MAP_YEARS:
                c = counts[q, loc, y]
                scope = 'trend' if loc in TREND else 'map'
                if not is_b and loc in TRIO and y in MAP_YEARS:
                    scope = 'trend_and_map'
                status = 'grid_present_needs_review'
                if c['conflict']:
                    status = 'conflicts'
                elif not (c['main'] or c['aggregate']):
                    status = 'missing'
                elif c['main'] < upper and not (is_b and c['aggregate'] == alternative):
                    status = 'partial_or_unavailable'
                total[status] += 1
                for field in ('main', 'aggregate', 'optional', 'conflict'):
                    total[field] += c[field]
                cov.writerow((q, scope, loc, y, upper, c['main'], upper - c['main'], alternative,
                              c['aggregate'], c['optional'], c['conflict'], status))
        for field, choices in [('age', required_age), ('cause', QCAUSE[q]), ('metric', metrics),
                               ('measure', QMEASURE[q]), ('sex', SEXES), ('risk', QRISK[q]),
                               ('year', YEARS)]:
            for v in choices:
                freq.writerow((q, field, v, dims[q, field, v], 'core_or_65plus' if is_b and field == 'age' else 'core'))
        if is_b:
            freq.writerow((q, 'age', '65+', dims[q, 'age', '65+'], 'alternative'))
        if q == '2A':
            for s in ('15-49', '50-64'):
                freq.writerow((q, 'age', s, dims[q, 'age', s], 'optional'))
        if q == '3A':
            freq.writerow((q, 'cause', 'Gout', dims[q, 'cause', 'Gout'], 'optional'))
        retained = total['main'] + total['optional'] + total['aggregate']
        state = 'grid_present_needs_review'
        if not retained:
            state = 'no_usable_records'
        elif total['conflict'] or total['partial_or_unavailable'] or total['missing'] or problems:
            state = 'partial_or_needs_review'
        summary[q] = dict(file=QUEUES[q] if retained else None, retained=retained, status=state, **total)
    return summary


def export(db, schemas, keys, countries, out, stack, stats):
    counts = defaultdict(Counter)
    dims = Counter()
    header_out = ['stage_' + d for d in DIMS] + ['stage_source', 'stage_record']
    writers = {}
    layouts = {}
    for q, filename in QUEUES.items():
        columns = list(dict.fromkeys(name for sid, sc in schemas.items()
                                     if stats[sid-1].get('matched_' + q, 0) for name in sc[0]))
        for sid, sc in schemas.items():
            if stats[sid-1].get('matched_' + q, 0):
                layouts[q, sid] = [sc[0].index(name) if name in sc[0] else -1 for name in columns]
        writers[q] = [filename, header_out + columns, None]
    for code, sid, record, body, bad in db.execute('SELECT * FROM data ORDER BY k'):
        key = keys.unpack(code)
        q, loc, y, age, sex, measure, metric, cause, risk = key
        if bad:
            counts[q, loc, y]['conflict'] += 1
            continue
        row = body.split(SEP)
        row.append('')
        filename, h, w = writers[q]
        if w is None:
            w = writers[q][2] = csvout(stack, out / filename, h)
        w.writerow(key + [sid, record] + [row[j] for j in layouts[q, sid]])
        counts[q, loc, y][row_type(q, age, cause)] += 1
        for d, v in zip(DIMS[2:], key[2:]):
            dims[q, d, v] += 1
    conf = csvout(stack, out / 'conflicts.csv', header_out + ['stage_reason', 'raw_json'])
    for code, sid, record, body, reason in db.execute('SELECT * FROM conflicting ORDER BY k'):
        payload = dict(zip(schemas[sid][0], body.split(SEP)))
        conf.writerow(keys.unpack(code) + [sid, record, reason, json.dumps(payload, ensure_ascii=False)])
    problems = [r['source_id'] for r in stats if r['status'] != 'processed' or
                r['release'] == 'not_confirmed' or not r.get('has_ui_fields')]
    return {'input_sources_requiring_review': problems,
            'tables': coverage(out, stack, counts, dims, countries, problems)}


NOTES = """# GBD 2023 原始数据分拣与覆盖检查

输出用于核对下载范围。尚未转换为项目 R 脚本所需的分析输入。不要把这些混合指标表直接用于病例数求和。
保留原始列和原始值，stage_ 前缀列用于统一名称与追溯。stage_source 对应 sources.csv，stage_record 从表头为 1 开始。
程序仅流式读取明确列出的 CSV 或 ZIP 内的 CSV，不展开其他文件。建议保留官方原包。

- 有有效记录时才生成对应队列表。summary.json 列明每项状态。sources.csv 有原包哈希和源文件状态。
- coverage.csv 列出每个地理单位、年份的理论上界和实际值。dimensions.csv 报告指标计数。
- 1A、2A、3A 为 31 地点趋势包，加 204 个国家和地区的 1990、2000、2023 年。中印美与趋势包重叠部分只计一次。
- 1B、2B 仅 10 地点趋势，可用 65+ 汇总或完整七组。2A 的两个年轻参照组和 3A 的痛风均为可选。
- 3A 排除年龄标化人数。其余风险与疾病的某些指标组合可能不适用。缺项与理论上界之差需要人工核对，未插补或按零处理。
- 地名按英文筛选，默认国家名单为工作清单，需与实际导出名录比照。excluded.csv 汇总不匹配和范围外记录。
- 同一队列、地区、年份、年龄、性别、测量、度量、病因和风险的重复记录只保留一次。数值、区间或已有标识冲突的记录全部隔离到 conflicts.csv。
- 版本提示来自文件名，需核对网站导出设置。输入不含完整 names 时会拒绝处理。仅有名称时不推算 ID。
- 读取数字时务必按 Number、Rate、Percent 分开，特别是合并 85 岁以上分龄数据时需要相应的分母。不能直接相加率、百分比或不确定性上下界。

如只有部分包，可在全部下载后把旧包和新包一起传入，使用全新的 --out 路径重跑。
"""


def run(inputs, output, countries=COUNTRIES):
    paths = [Path(f).resolve(strict=True) for f in inputs]
    if not paths or any(not p.is_file() or p.suffix.lower() not in ('.zip', '.csv') for p in paths):
        raise ValueError('Pass individual CSV/ZIP files only')
    if len(countries) != 204 or len(names(countries)) != 204 or not set(TRIO) <= set(countries):
        raise ValueError('Expected 204 distinct country names, including China, India, United States of America')
    if set(countries) & (set(TREND) - set(TRIO)):
        raise ValueError('Aggregate in country roster')
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    lock = out / 'INCOMPLETE.txt'
    lock.write_text('Interrupted run. Do not use this folder unless this marker disappears.', encoding='utf8')
    locs = location_lookup(countries)
    keys = Keys(countries)
    dbfile = out / 'stage.sqlite'
    with contextlib.ExitStack() as stack:
        db = stack.enter_context(contextlib.closing(sqlite3.connect(dbfile)))
        db.executescript("""
          PRAGMA temp_store=FILE;
          PRAGMA cache_size=-98304;
          PRAGMA synchronous=NORMAL;
          CREATE TABLE data(k INTEGER PRIMARY KEY, sid INTEGER, n INTEGER, body TEXT, bad INTEGER);
          CREATE TABLE conflicting(k INTEGER, sid INTEGER, n INTEGER, body TEXT, reason TEXT);
        """)
        schemas = {}
        stats = process_sources(db, paths, locs, keys, schemas, stack, out)
        summary = export(db, schemas, keys, countries, out, stack, stats)
    dbfile.unlink()
    (out / 'README.md').write_text(NOTES, encoding='utf-8-sig')
    summary['roster'] = 'default_screening_list' if countries is COUNTRIES else 'user_supplied'
    (out / 'summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    lock.unlink()
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, required=True, help='A new directory that does not yet exist')
    ap.add_argument('--countries', type=Path, help='Optional UTF-8 country roster, 204 names, one per line')
    ap.add_argument('files', type=Path, nargs='+', help='Explicit IHME .zip or .csv files')
    args = ap.parse_args()
    countries = COUNTRIES
    if args.countries:
        countries = tuple(s.strip() for s in args.countries.read_text(encoding='utf-8-sig').splitlines() if s.strip())
    summary = run(args.files, args.out, countries)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0 if any(s['retained'] for s in summary['tables'].values()) else 2


if __name__ == '__main__':
    raise SystemExit(main())

