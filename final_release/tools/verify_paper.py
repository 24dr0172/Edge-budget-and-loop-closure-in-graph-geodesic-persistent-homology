"""Check the detection-focused manuscript against its saved evidence.

This checks numerical claims, references, figure inventory, selected seed
replays, and the compiled PDF's basic identity. It is not a proof checker.
"""
from pathlib import Path
import argparse
import csv
import importlib.util
import json
import re
from statistics import median
import subprocess
import sys
import hashlib
import zipfile
sys.dont_write_bytecode = True
import numpy as np
from manuscript_figures import MANUSCRIPT_FILES, FIGURES, verify_figures
import evidence

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'results' / 'detection_rank_sweep'


def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def section(text, start, end):
    start_at = text.index(start)
    return text[start_at:text.index(end, start_at)]


def check(condition, description):
    if not condition:
        raise AssertionError(description)


def main(paper):
    text = (paper / 'combined.tex').read_text()
    labels = re.findall(r'\\label\{([^}]+)\}', text)
    refs = re.findall(r'\\(?:ref|eqref)\{([^}]+)\}', text)
    citations = {c.strip() for block in re.findall(
        r'\\cite\w*\*?(?:\[[^\]]*\])*\{([^}]+)\}', text) for c in block.split(',')}
    bibliography = re.findall(r'\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}', text)
    check(len(labels) == len(set(labels)), 'duplicate labels')
    check(not (set(refs) - set(labels)), 'unresolved cross-references')
    check(len(bibliography) == len(set(bibliography)), 'duplicate bibliography keys')
    check(citations == set(bibliography), 'unresolved or unused bibliography entries')
    citation_number = {key: i for i, key in enumerate(bibliography, start=1)}
    for block in re.findall(r'\\citep\*?(?:\[[^\]]*\])*\{([^}]+)\}', text):
        numbers = [citation_number[key.strip()] for key in block.split(',')]
        check(numbers == sorted(numbers), f'numeric citation order: {block}')
    check(all((ROOT / x).exists() for x in re.findall(r'\\path\{([^}]+)\}', text)),
          'manuscript release path missing')
    manuscript_record = verify_figures(ROOT)
    source_titles=re.findall(r'\\title\{([^}]+)\}', text)
    check([' '.join(title.replace(r'\\', ' ').split()) for title in source_titles] ==
          [manuscript_record['title']], 'source title')
    inputs = re.findall(r'\\input\{([^}]+)\}', text)
    check([path.removesuffix('.tex') for path in inputs] ==
          ['figures/' + name.removesuffix('.tex') for name in FIGURES], 'TikZ inputs and order')
    check(re.findall(r'\\label\{fig:([^}]+)\}', text) == [
        'closure-schematic', 'short-hops', 'arc-support-fan', 'rank-containment',
        'triangle-boundaries', 'ellipse'], 'numbered figure labels')
    for name in FIGURES:
        check((paper / 'figures' / name).read_bytes() ==
              (ROOT / 'manuscript_figures' / name).read_bytes(), f'manuscript figure: {name}')
    check(re.findall(r'\\label\{(tab:[^}]+)\}', text) ==
          ['tab:rank-scaling', 'tab:radial-noise', 'tab:smooth-enlargement'], 'table labels')
    appendix = text[text.index(r'\appendix'):]
    check(re.findall(r'\\section\{([^}]+)\}', appendix) == [
        'Local geometry of smooth curves', 'Equal distances and the loop along the curve',
        'Comparison with cyclic graphs',
        'Simulations of radius enlargement', 'Computational details'],
        'appendix order')

    spec = importlib.util.spec_from_file_location('detection_sweep', ROOT / 'code/rank_table_sweep.py')
    sweep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sweep)
    import radial_noise_knn as noise_study

    config = json.loads((ROOT / 'code/config.json').read_text())
    summary = {(int(r['n']),r['profile'],r['method']):r for r in rows(DATA/'summary.csv')}
    check(len(summary) == 24, 'rank summary inventory')
    table = section(text,r'\label{tab:rank-scaling}',r'\end{table}')
    method_names = {'OR_kNN':r'Symmetric $k$NN','mutual_kNN':r'Mutual $k$NN'}
    displayed = {}
    for line in table.splitlines():
        cells = [v.strip() for v in line.rstrip('\\ ').split('&')]
        if len(cells)==5 and cells[0] in method_names.values():
            displayed[cells[0]] = cells[1:]
    for n, reps in sweep.SETTINGS:
        with np.load(DATA / f'samples_{n}.npz',allow_pickle=False) as data:
            ranks, gaps = data['ranks'], data['largest_gap']
        check(ranks.shape==(reps,3,2,2) and gaps.shape==(reps,3), f'array shape {n}')
        check(np.max(gaps)<1/3 and np.all(ranks[...,0]<=ranks[...,1]),f'gap/rank validity {n}')
        for j in (0,reps//2,reps-1):
            expected_ranks, expected_gaps = sweep.sample(n,j)
            check(np.array_equal(ranks[j],expected_ranks) and np.array_equal(gaps[j],expected_gaps),
                  f'seed replay {n}/{j}')
        for p, profile in enumerate(sweep.PROFILES):
            for m, method in enumerate(sweep.METHODS):
                rec=summary[n,profile,method]
                extra=ranks[:,p,m,1]-ranks[:,p,m,0]
                count=int(np.count_nonzero(extra==0))
                check(int(rec['samples'])==reps and int(rec['tied'])==count, f'counts {n}/{profile}/{method}')
                check(abs(float(rec['tie_percent'])-100*count/reps)<1e-11, 'rank summary percentage')
                lo,hi=sweep.wilson(count,reps)
                check(abs(float(rec['wilson_lo_percent'])-100*lo)<1e-11 and
                      abs(float(rec['wilson_hi_percent'])-100*hi)<1e-11, 'Wilson bounds')
                check(100*(hi-lo)/2 < (.7 if reps==20000 else 1.4), 'reported interval widths')
                check(all(int(rec[f'plus{j}'])==int(np.count_nonzero(extra<=j)) for j in (1,2,3)),
                      'extra-rank counts')
                if profile != "uniform":
                    continue
                cell=displayed[method_names[method]][[128,512,4096,32768].index(n)]
                check(cell==f'{100*count/reps:.1f}', f'Table 1 entry {n}/{profile}/{method}')
    check(len(displayed)==2, 'Table 1 rows')
    introduction = section(text, r'\section{Introduction}', r'\section{Preliminaries}').replace('$', '')
    circle_results = section(text, r'\label{tab:rank-scaling}', r'\label{sec:radial-noise}').replace('$', '')
    conclusion = section(text, r'\section{Conclusion}', r'\section*{Statements and Declarations}').replace('$', '')
    miss_ranges = []
    for method in sweep.METHODS:
        uniform_rows = [summary[n, 'uniform', method] for n, _ in sweep.SETTINGS]
        misses = [100 - float(row['tie_percent']) for row in uniform_rows]
        low, high = f'{min(misses):.1f}', f'{max(misses):.1f}'
        tex_range = low + '--' + high + r'\%'
        check(tex_range in introduction and tex_range in circle_results, f'observed miss range for {method}')
        miss_ranges.append(f'{low}–{high}%')
    nonconsecutive = evidence.clean_circle(config)
    audit=sweep.audit_local(29100000,24)
    check(audit['samples']==24 and audit['full_connectivity_checks']==48,'local/full rank replay')

    clean_protocol = section(text, 'For the uniform samples we also counted', r'\FloatBarrier')
    check(re.findall(r'\$([0-9.]+)\\%\$', clean_protocol) == nonconsecutive,
          'Appendix E median non-consecutive edge shares')

    noise_protocol = config['radial_noise']
    noise_text = section(text, r'\label{sec:radial-noise}', r'\section{')
    noise_bounds = re.search(r'independent uniform draws on\s+\$\[(-?\d+),\s*(-?\d+)\]\$', noise_text)
    check(noise_bounds and noise_protocol['distribution'] ==
          {'family': 'uniform', 'interval': list(map(int, noise_bounds.groups()))},
          'radial-noise distribution in the manuscript and configuration')
    check(noise_protocol['n'] == noise_study.N
          and noise_protocol['amplitudes'] == list(noise_study.AMPLITUDES)
          and noise_protocol['seeds_inclusive'] == [noise_study.SEEDS.start, noise_study.SEEDS.stop - 1]
          and noise_protocol['uniform_draw_seed_offset'] == noise_study.graph.NOISE_SEED_OFFSET
          and noise_protocol['cutoffs_of_noise_free_reference_lifetime'] == [.25, .5],
          'radial-noise reproduction protocol')
    median_limit = re.search(r'median\s+longest interval is less than \$([0-9.]+)\\%\$', noise_text)
    check(median_limit, 'reported radial-noise median lifetime bound')
    noise_seeds = set(noise_study.SEEDS)
    noise=rows(ROOT/'results/radial_noise_knn.csv')
    table=section(text,r'\label{tab:radial-noise}',r'\end{table}')
    observed={}
    for line in table.splitlines():
        cells=[v.strip().strip('$') for v in line.rstrip('\\ ').split('&')]
        if len(cells)==7 and all(v.isdecimal() for v in cells[1:]):
            observed[float(cells[0])]=list(map(int,cells[1:]))
    check(len(noise)==3200 and len(observed)==4,'radial-noise inventory')
    for record in noise:
        ratio=float(record['longest_ratio'])
        check(int(record['empty'])==int(ratio==0) and
              int(record['at_least_quarter'])==int(ratio>=.25) and
              int(record['at_least_half'])==int(ratio>=.5),'radial-noise lifetime flags')
        check(record['at_least_quarter'] == record['at_least_half'],
              'Table 2 quarter- and half-lifetime cutoffs agree')
        if float(record['delta'])==0:
            check(int(record['empty'])==1-int(record['all_consecutive']),'clean radial-noise baseline')
    winding=rows(ROOT/'results/radial_noise_winding.csv')
    expected_winding={(r['seed'],r['method']):r for r in noise
                      if float(r['delta'])==.01 and int(r['at_least_half'])==1}
    check(len(winding)==len(expected_winding)==258 and
          len({(r['seed'],r['method']) for r in winding})==258,'noise winding inventory')
    for r in winding:
        original=expected_winding[r['seed'],r['method']]
        check(r['k']==original['k'] and original['all_consecutive']=='0' and
              int(r['winding_one_fundamental_cycles'])>0 and
              3<=int(r['shortest_winding_one_cycle_vertices'])<512,'noise winding witness')
    baseline={(r['seed'],r['method']):r for r in noise if float(r['delta'])==0}
    check(set(observed) == set(noise_study.AMPLITUDES), 'Table 2 noise amplitudes')
    cutoff_misses = {method: [] for method in sweep.METHODS}
    for delta in noise_study.AMPLITUDES:
        actual=[]
        for method in sweep.METHODS:
            group=[r for r in noise if float(r['delta'])==delta and r['method']==method]
            check(len(group) == len(noise_seeds) and {int(r['seed']) for r in group} == noise_seeds,
                  'radial pairing')
            actual += [sum(int(r[k]) for r in group) for k in ('empty','at_least_half','all_consecutive')]
            missed = sum(int(r['at_least_half']) == 0 for r in group)
            cutoff_misses[method].append(100 * missed / len(group))
            if delta == .002:
                ratio = median(float(r['longest_ratio']) for r in group)
                check(100 * ratio < float(median_limit[1]),
                      f'radial-noise median lifetime ratio: {method}')
            if delta==.01:
                changed=sum(int(r['at_least_half']) and not int(baseline[r['seed'],method]['at_least_half']) for r in group)
                check(changed==({'OR_kNN':80,'mutual_kNN':86}[method]),'paired noise transitions')
        check(observed[delta]==actual,f'Table 2 at {delta}')

    conclusion = ' '.join(conclusion.split())
    for method, values in cutoff_misses.items():
        low, high = min(values), max(values)
        rule = method_names[method].split()[0].lower()
        expected = f'{low:g}--{high:g}' + r'\% of the ' + rule + ' kNN'
        check(expected in conclusion, f'conclusion half-lifetime miss range for {method}')
        miss_ranges.append(f'{low:g}–{high:g}%')

    evidence.peanut_diagrams()

    circle={(int(r['n']),round(1+float(r['epsilon']),2)):r for r in rows(ROOT/'results/radius_enlargement/summary.csv')}
    extra={(int(r['n']),float(r['alpha'])):r for r in rows(ROOT/'results/radius_enlargement_extra/summary.csv')}
    curves={(int(r['n']),float(r['alpha']),r['curve']):r for r in rows(ROOT/'results/smooth_curve_enlargement/summary.csv')}
    radius_protocol = config['radius_enlargement']
    check(set(extra) == {(n, 2.) for n in radius_protocol['large_circle_alpha_2_sizes']}
          and all(int(r['samples']) == radius_protocol['large_circle_alpha_2_samples']
                  for r in extra.values()), 'Table 3 larger circle cohorts')
    samples_per_curve_and_size = {(n, curve, int(r['samples'])) for (n, _, curve), r in curves.items()}
    check(samples_per_curve_and_size == {
        (n, curve, radius_protocol['ellipse_and_peanut_samples_per_size'])
        for n in radius_protocol['sizes'] for curve in ('ellipse', 'peanut')
    }, 'Table 3 smooth-curve cohorts')
    total_samples = sum(samples for _, _, samples in samples_per_curve_and_size)
    smooth_protocol = json.loads((ROOT / 'results/smooth_curve_enlargement/config.json').read_text())
    check(total_samples == radius_protocol['ellipse_and_peanut_total_samples']
          == smooth_protocol['new_clouds']
          and 2 * smooth_protocol['new_clouds_per_curve'] == total_samples,
          'smooth-curve cohort totals')
    radius_appendix = section(text, r'\label{app:radius-enlargement}', r'\section{')
    check(f'${total_samples:,}$ point sets in all'.replace(',', '{,}') in radius_appendix,
          'Appendix D smooth-curve cohort total')
    table=section(text,r'\label{tab:smooth-enlargement}',r'\end{table}').replace('{,}', ',')
    observed={}
    for line in table.splitlines():
        cells=[v.strip().strip('$').replace(',','') for v in line.rstrip('\\ ').split('&')]
        if len(cells)==7:
            try: observed[int(cells[1]),float(cells[0])]=[float(x) for x in cells[2:]]
            except ValueError: pass
    check(len(observed)==12 and set(observed)==set(circle),'Table 3 inventory')
    for (n,a), vals in observed.items():
        c=circle[n,a]; e=curves[n,a,'ellipse']; p=curves[n,a,'peanut']
        truth=[100*float(extra.get((n,a),c)['miss_rate']),100*float(e['miss_rate']),
               100*float(p['miss_rate']),100*float(c['spacing_probability']),
               100*float(c['asymptotic_probability'])]
        check(all(abs(x-y)<.000051 for x,y in zip(vals,truth)), f'Table 3 at {n}/{a}')

    evidence.locality_and_spot_checks()
    check('$13{,}050$ full-diagram spot checks' in radius_appendix,
          'Appendix D separate full-diagram spot checks')
    evidence.certificates()
    pdf=paper/'combined.pdf'
    pdfinfo=subprocess.check_output(['pdfinfo',str(pdf)],text=True)
    pdftext=subprocess.check_output(['pdftotext',str(pdf),'-'],text=True)
    check(int(re.search(r'^Pages:\s+(\d+)',pdfinfo,re.M)[1]) == manuscript_record['pages'],'PDF page count')
    check(re.search(r'^Title:\s+(.+)$', pdfinfo, re.M)[1] == manuscript_record['title'],
          'PDF title metadata')
    check(' '.join(pdftext.split()).startswith(manuscript_record['title'] + ' ') and
          all(span in pdftext for span in miss_ranges),'PDF identity')
    package=ROOT.parent
    overleaf=package/'focused-overleaf'
    check((overleaf/'main.tex').read_bytes()==(paper/'combined.tex').read_bytes(),'Overleaf source synchronization')
    captions = re.findall(r'^Fig\. ([0-9]+) ', pdftext, re.M)
    check(captions == list('123456'), 'PDF figure captions')
    remark = ('Remark 1. An ε-neighbourhood graph can acquire a persistent cycle '
              'before all consecutive edges are present.')
    check(remark in ' '.join(pdftext.split()), 'PDF Remark 1')
    expected = {'main.tex', 'README.md'}
    for name in FIGURES:
        path = 'figures/' + name
        expected.add(path)
        check((overleaf / path).read_bytes() == (paper / path).read_bytes(),
              f'Overleaf figure synchronization: {name}')
    with zipfile.ZipFile(package / 'focused-overleaf.zip') as z:
        check(len(z.namelist()) == len(expected) and set(z.namelist()) == expected,
              'Overleaf zip contents')
        for name in z.namelist():
            check(z.read(name)==(overleaf/name).read_bytes(),'Overleaf zip synchronization')
    manifest=json.loads((ROOT/'manifest.json').read_text())
    actual={str(p.relative_to(ROOT)) for p in ROOT.rglob('*') if p.is_file() and p!=ROOT/'manifest.json'
            and '__pycache__' not in p.parts and p.suffix!='.pyc'}
    check(MANUSCRIPT_FILES <= actual and set(manifest['sha256']) == actual - MANUSCRIPT_FILES,'release manifest inventory')
    for name,want in manifest['sha256'].items():
        check(hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==want,f'release checksum: {name}')
    print('PASS: 31 pages, six captions, Remark 1, seven TikZ files, references, figure and appendix inventory, 8 Table 1 cells, 12 seed replays,')
    print('      clean-circle and conclusion miss ranges, 24 local/full-rank rechecks and clean-circle checks,')
    print('      radial-noise, locality, peanut and radius checks, PDF identity,')
    print('      Overleaf synchronization and the complete release manifest.')
    print('This checks the reported evidence and document consistency, not the proofs.')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--manuscript-dir',type=Path,default=ROOT.parent/'main-paper')
    main(parser.parse_args().manuscript_dir.resolve())
