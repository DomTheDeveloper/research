"""Compare word-63 receipts. Timestamps and elapsed times are not proof data."""
from pathlib import Path
import gzip
import json

def require(condition, message):
    if not condition:
        raise ValueError(message)

def load_snapshot(path):
    with gzip.open(path, 'rt') as stream:
        data = json.load(stream)
    rows = data.pop('results')
    indexed = {row['group']: row for row in rows}
    require(len(indexed) == len(rows) == 9628, 'wrong size or duplicate group')
    require(set(data) == {'partition', 'witnesses', 'binding'}, 'unknown header')
    require(all(row['binding'] == data['binding'] for row in rows), 'mixed build')
    return data, indexed

def decision(row):
    return {k: v for k, v in row.items() if k not in ('cpu_ns','wall_ns','elapsed_s')}

if __name__ == '__main__':
    folder = Path(__file__).resolve().parent
    header, a = load_snapshot(folder / 'snapshot.json.gz')
    second, b = load_snapshot(folder / 'overlap.json.gz')
    require(header == second, 'different input data or build')
    require(a.keys() == b.keys(), 'different group lists')
    for key in sorted(a):
        require(decision(a[key]) == decision(b[key]), key)
    total = sum(row['visits'] for row in a.values())
    changed = [row for key, row in a.items() if row != b[key]]
    repeated = sum(row['visits'] for row in changed)
    require((total,len(changed),repeated) == (12679811755,2218,6953871818), 'unexpected totals')
    print(len(a), 'matching decisions and', total, 'visits per ledger')
    print(len(a)-len(changed), 'identical receipts')
    print(len(changed), 'groups with different timing data covering', repeated, 'visits')
    print('This comparison cannot establish search correctness or independence.')

