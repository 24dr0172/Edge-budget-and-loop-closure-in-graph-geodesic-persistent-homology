"""Verify numerical results without the manuscript, TeX or Poppler."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import median

sys.dont_write_bytecode = True
import verify_release
import evidence
from verify_release import ROOT, check, rows
from build_tables import METHODS, tables, verify_tables


def check_noise(records):
    import radial_noise_knn as noise
    protocol = json.loads((ROOT/'code/config.json').read_text())['radial_noise']
    check(protocol['n'] == noise.N and protocol['amplitudes'] == list(noise.AMPLITUDES)
          and protocol['seeds_inclusive'] == [noise.SEEDS.start, noise.SEEDS.stop - 1]
          and protocol['uniform_draw_seed_offset'] == noise.graph.NOISE_SEED_OFFSET
          and protocol['distribution'] == {'family': 'uniform', 'interval': [-1, 1]}
          and protocol['cutoffs_of_noise_free_reference_lifetime'] == [.25, .5], 'noise protocol')
    check(all(r['at_least_quarter'] == r['at_least_half'] for r in records), 'cutoff agreement')
    saved = {(float(r['delta']), r['method']): r for r in records
             if int(r['seed']) == noise.SEEDS.start}
    replay = noise.evaluate(noise.SEEDS.start)
    check(len(saved) == len(replay) == 8, 'radial replay inventory')
    for row in replay:
        expected = saved[row[1], row[2]]
        for name, value in zip(noise.FIELDS, row, strict=True):
            if name == 'longest_ratio':
                ok = math.isclose(value, float(expected[name]), rel_tol=1e-10, abs_tol=1e-12)
            else:
                ok = str(value) == expected[name]
            check(ok, f'radial replay {row[:3]}: {name}')
    for method, transitions, limits in zip(METHODS, (80, 86), ((66.5, 67.75), (67.75, 70.25))):
        groups = {}
        rates = []
        for delta in noise.AMPLITUDES:
            group = {int(r['seed']): r for r in records
                     if r['method'] == method and float(r['delta']) == delta}
            check(set(group) == set(noise.SEEDS), f'paired seeds for {method}, {delta}')
            groups[delta] = group
            rates.append(100 * sum(r['at_least_half'] == '0' for r in group.values()) / len(group))
        check((min(rates), max(rates)) == limits, f'half-lifetime miss rates for {method}')
        check(all(int(r['empty']) + int(r['all_consecutive']) == 1 for r in groups[0].values()),
              'noise-free baseline')
        check(median(float(r['longest_ratio']) for r in groups[.002].values()) < .003,
              'median lifetime ratio')
        check(sum(groups[0][s]['at_least_half'] == '0' and groups[.01][s]['at_least_half'] == '1'
                  for s in noise.SEEDS) == transitions, 'paired transitions')


def main():
    if not __debug__:
        sys.exit('Run with assertions enabled (remove -O and PYTHONOPTIMIZE).')
    verify_release.main()
    config = json.loads((ROOT/'code/config.json').read_text())
    verify_tables(tables(ROOT/'results'))
    check(evidence.clean_circle(config) == ['73.3', '76.6', '82.3'], 'non-consecutive edge shares')
    check_noise(rows(ROOT/'results/radial_noise_knn.csv'))
    evidence.peanut_diagrams()
    evidence.locality_and_spot_checks()
    evidence.certificates()
    print('PASS: 92 table values, 660 clean-circle events, 3,200 noise rows, 300 peanut cases,')
    print('      60 locality samples, 13,050 spot checks, 123 exceptions and 6,000 interpolation decisions.',
          flush=True)
    with tempfile.TemporaryDirectory() as folder:
        jobs = [
            ['verify_intrinsic_circle.py'], ['polygon_certificate.py'],
            ['verify_small_examples.py', '--report', str(Path(folder)/'small.json')],
            ['verify_natural_instance.py', '--report', str(Path(folder)/'ellipse.json')],
            ['clean_circle.py', '--seed', '20310101', '--profile', 'uniform'],
            ['peanut_detection.py', '--seed', '20361021', '--alpha', '0.4',
             '--method', 'R2_global', '--closure-only'],
            ['radius_enlargement_check.py', '--verify'],
            ['radius_enlargement_extra.py', '--verify'],
            ['smooth_curve_enlargement.py', '--verify'],
        ]
        for script, *args in jobs:
            subprocess.run([sys.executable, str(ROOT/'code'/script), *args],
                           check=True, stdout=subprocess.DEVNULL)
            print('PASS:', script, flush=True)
    print('Numerical verification complete. Full study generation is a separate step.')


if __name__ == '__main__':
    main()
