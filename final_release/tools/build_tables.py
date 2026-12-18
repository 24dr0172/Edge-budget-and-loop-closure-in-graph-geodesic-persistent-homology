"""Recreate the three numerical tables from the distributed results."""
import argparse
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SIZES = (128, 512, 4096, 32768)
METHODS = ('OR_kNN', 'mutual_kNN')
RULES = ('Symmetric kNN', 'Mutual kNN')


def read_csv(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def tables(results):
    # The last dimension stores (k_conn, k_close). Profile zero is uniform.
    rank = [['Rule', *map(str, SIZES)], *[[name] for name in RULES]]
    for n in SIZES:
        with np.load(results/f'detection_rank_sweep/samples_{n}.npz', allow_pickle=False) as data:
            uniform = data['ranks'][:, 0]
            if uniform.shape != (5000 if n == 32768 else 20000, 2, 2):
                raise ValueError(f'Incorrect uniform rank inventory at n={n}')
            for i in range(2):
                ties = np.count_nonzero(uniform[:, i, 0] == uniform[:, i, 1])
                rank[i+1].append(f'{100 * ties / len(uniform):.1f}')

    noise = read_csv(results/'radial_noise_knn.csv')
    counts = [['delta', *[f'{name} {label}' for name in RULES
                          for label in ('empty', 'meets cutoff', 'contains R')]]]
    for delta in (0, .0005, .002, .01):
        row = [f'{delta:g}']
        for method in METHODS:
            group = [r for r in noise if float(r['delta']) == delta and r['method'] == method]
            if len(group) != 400 or len({r['seed'] for r in group}) != 400:
                raise ValueError(f'Incorrect noise inventory for {delta}, {method}')
            row.extend(str(sum(int(r[k]) for r in group))
                       for k in ('empty', 'at_least_half', 'all_consecutive'))
        counts.append(row)

    circle = {(int(r['n']), round(1+float(r['epsilon']), 2)): r
              for r in read_csv(results/'radius_enlargement/summary.csv')}
    extra = {(int(r['n']), float(r['alpha'])): r
             for r in read_csv(results/'radius_enlargement_extra/summary.csv')}
    curves = {(int(r['n']), float(r['alpha']), r['curve']): r
              for r in read_csv(results/'smooth_curve_enlargement/summary.csv')}
    enlargement = [['alpha', 'n', 'Circle', 'Ellipse', 'Peanut', 'Spacing', 'Asymptotic']]
    for alpha in (1.25, 1.5, 2):
        for n in SIZES:
            base = circle[n, alpha]
            # Only the observed circle rate changes for the large doubling runs.
            observed = extra[n, alpha] if alpha == 2 and n >= 4096 else base
            rates = [int(r['misses']) / int(r['samples']) for r in
                     (observed, curves[n, alpha, 'ellipse'], curves[n, alpha, 'peanut'])]
            rates.extend(float(base[k]) for k in ('spacing_probability', 'asymptotic_probability'))
            enlargement.append([f'{alpha:g}', str(n), *[f'{100*x:.4f}' for x in rates]])
    return rank, counts, enlargement


def verify_tables(data):
    for i, table in enumerate(data, 1):
        with (ROOT/f'tools/expected/table{i}.csv').open(newline='') as stream:
            expected = list(csv.reader(stream))
        if table != expected:
            raise ValueError(f'Table {i} differs from the reported values: {table}')


def write_tables(data, destination):
    destination.mkdir(parents=True, exist_ok=True)
    for i, table in enumerate(data, 1):
        with (destination/f'table{i}.csv').open('w', newline='') as stream:
            csv.writer(stream, lineterminator='\n').writerows(table)
    headings = [
        r'Rule & 128 & 512 & 4,096 & 32,768 \\',
        r'& \multicolumn{3}{c}{Symmetric $k$NN} & \multicolumn{3}{c}{Mutual $k$NN}\\'
        r'\cmidrule(lr){2-4}\cmidrule(l){5-7}'
        r'$\delta$ & Empty & Meets cutoff & Contains $R$ & Empty & Meets cutoff & Contains $R$\\',
        r'$\alpha$ & $n$ & Circle & Ellipse & Peanut & Spacing & Asymptotic\\'
        r'& & Diagram miss & $B>\alpha c_{(n-1)}$ & $B>\alpha c_{(n-1)}$ & & \\']
    titles = ['Ties at connectivity on the circle (percent)',
              'Radial noise at connectivity (counts out of 400)',
              'Miss rates after radius enlargement (percent)']
    with (destination/'tables.tex').open('w') as out:
        print(r'\documentclass[11pt]{article}\usepackage[margin=18mm]{geometry}'
              r'\usepackage{booktabs}\begin{document}\small', file=out)
        for i, table in enumerate(data):
            print(r'\begin{center}\textbf{Table ' + str(i+1) + '. ' + titles[i] + r'}\par\medskip', file=out)
            print(r'\begin{tabular}{' + ('lrrrr' if i == 0 else 'rrrrrrr') + r'}\toprule', file=out)
            print(headings[i], r'\midrule', file=out)
            for row in table[1:]:
                cells = row.copy()
                if i == 2:
                    cells[1] = f'{int(row[1]):,}'
                print(' & '.join(cells).replace('kNN', '$k$NN'), r'\\', file=out)
            print(r'\bottomrule\end{tabular}\end{center}\bigskip', file=out)
        print(r'\end{document}', file=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=ROOT/'results')
    parser.add_argument('--output', type=Path, default=ROOT.parent/'reproduced')
    args = parser.parse_args()
    if args.output.resolve().is_relative_to(ROOT):
        parser.error('Choose an output directory outside the release.')
    data = tables(args.results)
    write_tables(data, args.output)
    verify_tables(data)
    print(f'PASS: Tables 1–3 match all 92 reported values. Files written to {args.output}')
