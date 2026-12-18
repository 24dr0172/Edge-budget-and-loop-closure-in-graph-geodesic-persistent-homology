"""Compare a separate results directory with the archived scientific outputs."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

REFERENCE = Path(__file__).resolve().parents[1] / 'results'
FORMATS = {'.csv', '.json', '.npz'}
PROVENANCE = {'script_sha256', 'verification_script_sha256', 'generation_script_sha256'}
ATOL = 1e-12
RTOL = 1e-10


def require(ok, where):
    if not ok:
        raise ValueError(where)


def compare(a, b, where):
    if type(a) is not type(b):
        raise ValueError(f'{where}: different data types')
    if isinstance(a, dict):
        require(a.keys() == b.keys(), f'{where}: changed fields {a.keys() ^ b.keys()}')
        for key in a:
            compare(a[key], b[key], f'{where}/{key}')
    elif isinstance(a, list):
        require(len(a) == len(b), f'{where}: different lengths')
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f'{where}[{i}]')
    elif isinstance(a, float):
        require((math.isnan(a) and math.isnan(b)) or
                math.isclose(a, b, abs_tol=ATOL, rel_tol=RTOL), f'{where}: {a} versus {b}')
    else:
        require(a == b, f'{where}: {a!r} versus {b!r}')


def cell(value):
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return value


def compare_file(name, left, right):
    if left.suffix == '.json':
        a, b = (json.loads(p.read_text()) for p in (left, right))
        if isinstance(a, dict) and isinstance(b, dict):
            skip = PROVENANCE.copy()
            if name == 'detection_rank_sweep/protocol.json':
                skip.add('seconds')
            for k in sorted(skip):
                if a.pop(k, None) != b.pop(k, None):
                    print(f'Metadata differs: {name} / {k}')
        compare(a, b, name)
    elif left.suffix == '.csv':
        with left.open(newline='') as f, right.open(newline='') as g:
            a, b = csv.reader(f), csv.reader(g)
            compare(next(a), next(b), f'{name} header')
            for i, (x, y) in enumerate(zip(a, b, strict=True), 2):
                compare(list(map(cell, x)), list(map(cell, y)), f'{name} line {i}')
    else:
        with np.load(left, allow_pickle=False) as a, np.load(right, allow_pickle=False) as b:
            require(set(a.files) == set(b.files), f'{name}: array names changed')
            for k in a.files:
                x, y = a[k], b[k]
                require(x.shape == y.shape and x.dtype == y.dtype, f'{name}/{k}: shape or dtype')
                if x.dtype.kind in 'fc':
                    np.testing.assert_allclose(y, x, atol=ATOL, rtol=RTOL,
                                               equal_nan=True, err_msg=f'{name}/{k}')
                else:
                    require(np.array_equal(x, y), f'{name}/{k}: values differ')


def inventory(folder):
    return {p.relative_to(folder).as_posix() for p in folder.rglob('*')
            if p.is_file() and p.suffix in FORMATS}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path, help='results directory of the rerun copy')
    args = parser.parse_args()
    if not args.results.is_dir() or args.results.samefile(REFERENCE):
        parser.error('Supply a separate results directory.')
    expected = inventory(REFERENCE)
    found = inventory(args.results)
    require(expected == found, f'Missing: {sorted(expected-found)}; extra: {sorted(found-expected)}')
    changed = 0
    for name in sorted(expected):
        left, right = REFERENCE/name, args.results/name
        changed += left.read_bytes() != right.read_bytes()
        compare_file(name, left, right)
    print(f'PASS: {len(expected)} numerical files agree. {changed} files differ in bytes.')
    print('Matching files can include unchanged copies. This does not establish which jobs ran.')


if __name__ == '__main__':
    main()
