"""Shared checks for the published numerical evidence, independent of LaTeX."""
import hashlib
import json
import re
from statistics import median

import numpy as np
from verify_release import ROOT, rows, check


def clean_circle(config):
    event_records=rows(ROOT/'results/clean_closure/events.csv')
    check(len(event_records)==660,'clean-circle event records')
    for method in ('R2_global','OR_kNN','mutual_kNN'):
        for event in ('first_connected','pre_completion','completion'):
            group=[r for r in event_records if r['method']==method and r['event']==event]
            check(len(group)==60 and len({(r['seed'],r['profile']) for r in group})==60,
                  'clean-circle sample inventory')
            check(all(r['connected']=='True' and int(float(r['h1_bars']))==(1 if event=='completion' else 0) for r in group),
                  'clean-circle event outcomes')
    for method, expected in (('OR_kNN', 22), ('mutual_kNN', 20)):
        group = [r for r in event_records
                 if r['method'] == method and r['event'] == 'smallest_connected_k']
        check(len(group) == 60 and all(r['connected'] == 'True' for r in group)
              and sum(float(r['h1_bars']) > 0 for r in group) == expected,
              f'Appendix E first connected integer k: {method}')
    clouds=rows(ROOT/'results/clean_closure/clouds.csv')
    check(len(clouds)==60,'clean-circle cloud inventory')
    for cloud in clouds:
        check(0<float(cloud['g_second'])<=float(cloud['g_max'])<1/3,'clean-circle gaps')
        sample=[r for r in event_records if r['seed']==cloud['seed'] and r['profile']==cloud['profile']]
        check(len(sample)==11,'clean-circle events per sample')
        for method in ('R2_global','OR_kNN','mutual_kNN'):
            budget={r['event']:int(r['M']) for r in sample if r['method']==method}
            check(budget['first_connected']<=budget['pre_completion'] and
                  budget['pre_completion']+1==budget['completion'],'clean-circle event budgets')
    events=rows(ROOT/'results/clean_closure/event_table.csv')
    for method in ('R2_global','OR_kNN','mutual_kNN'):
        for event in ('first_connected','pre_completion','completion'):
            record=next(r for r in events if r['method']==method and r['event']==event)
            check(int(record['attempted'])==int(record['connected'])==60 and
                  int(record['empty'])==(0 if event=='completion' else 60) and
                  int(record['nonempty'])==(60 if event=='completion' else 0),
                  f'clean full-diagram check {method}/{event}')
    consecutive = config['clean_circle']['n'] - 1
    nonconsecutive = []
    for method in ('OR_kNN', 'mutual_kNN', 'R2_global'):
        budgets = [int(r['M']) for r in event_records if r['method'] == method
                   and r['profile'] == 'uniform' and r['event'] == 'first_connected']
        check(len(budgets) == 20, f'Appendix E uniform prefix counts: {method}')
        share = median((budget - consecutive) / budget for budget in budgets)
        nonconsecutive.append(f'{100 * share:.1f}')
    return nonconsecutive


def peanut_diagrams():
    peanut=rows(ROOT/'results/first_nonempty/trials.csv')
    closure=rows(ROOT/'results/peanut_neck/trials.csv')
    for a in (0.4,0.6,0.8,0.9):
        for method in ('R2_global','OR_kNN','mutual_kNN'):
            first=[r for r in peanut if float(r['alpha'])==a and r['method']==method]
            near=[r for r in closure if float(r['alpha'])==a and r['method']==method]
            check(len(first)==len(near)==20,'peanut sample counts')
            expected=20 if a<.9 else {'R2_global':20,'OR_kNN':13,'mutual_kNN':18}[method]
            check(sum(r['at_closure']=='True' for r in first)==expected,'peanut first detection')
            check(all(r['short_hops_first']=='False' for r in first if r['early']=='True'),
                  'peanut early stops')
            supported=20 if a<.9 else {'R2_global':0,'OR_kNN':0,'mutual_kNN':2}[method]
            check(sum(r['closure_supported']=='True' for r in near)==supported,'peanut support')
            if a==.9:
                count={'R2_global':20,'OR_kNN':16,'mutual_kNN':20}[method]
                check(sum(int(r['closure_bars'])==1 for r in near)==count,'peanut closure intervals')
    # Cross-check every saved first and closure diagram and its event record.
    closure_by_key={(float(r['alpha']),r['seed'],r['method']):r for r in closure}
    check(len(peanut)==len(closure_by_key)==300,'peanut record inventory')
    for r in peanut:
        key=(float(r['alpha']),r['seed'],r['method'])
        near=closure_by_key[key]
        conn,close,first=map(int,(r['M_conn'],r['M_close'],r['M_first']))
        check((conn,close)==(int(near['M_conn']),int(near['M_close'])) and conn<=first<=close,
              'peanut event budgets')
        check(int(r['prefix_queries'])==first-conn+1 and
              (r['at_closure']=='True')==(first==close) and (r['early']=='True')==(first<close) and
              r['short_hops_first']==near['short_hops_first'],'peanut event flags')
        stem=f"a{float(r['alpha']):g}_seed{r['seed']}_{r['method']}.npz"
        with np.load(ROOT/'results/first_nonempty/checkpoints'/stem,allow_pickle=False) as z:
            first_bars=z['first_bars'].copy()
            check(len(first_bars)==int(r['first_bars']) and len(first_bars)>0,'saved first diagram count')
            check(np.all(first_bars[:,1]>first_bars[:,0]) and
                  abs(float(np.max(first_bars[:,1]-first_bars[:,0]))-float(r['first_longest_lifetime']))<1e-14,
                  'saved first diagram lifetimes')
            if r['method']=='R2_global':
                check(len(z['double_bars'])==int(r['double_bars']),'saved doubled-radius diagram count')
        if first==close:
            stem=f"a{float(r['alpha']):g}_seed{r['seed']}.npz"
            with np.load(ROOT/'results/peanut_neck/checkpoints'/stem,allow_pickle=False) as z:
                close_bars=z[f"{r['method']}_closure_bars"]
                order=lambda a: a[np.lexsort((a[:,1],a[:,0]))]
                check(first_bars.shape==close_bars.shape and
                      np.allclose(order(first_bars),order(close_bars),rtol=0,atol=5e-8),
                      'first and closure diagrams agree at the same event')
    for r in closure:
        stem=f"a{float(r['alpha']):g}_seed{r['seed']}.npz"
        with np.load(ROOT/'results/peanut_neck/checkpoints'/stem,allow_pickle=False) as z:
            for event in ('connection','closure'):
                bars=z[f"{r['method']}_{event}_bars"]
                last_death=float(np.max(bars[:,1])) if len(bars) else 0.
                check(len(bars)==int(r[event+'_bars']) and np.all(bars[:,1]>bars[:,0]) and
                      abs(last_death-float(r[event+'_last_death']))<1e-14,
                      f'saved peanut {event} diagram')
            birth=float(np.min(bars[:,0])) if len(bars) else 0.
            check(abs(birth-float(r['closure_birth']))<1e-14 and
                  (int(r['closure_unsupported_edges'])==0)==(r['closure_supported']=='True'),
                  'saved peanut closure details')
    radius=[r for r in peanut if r['method']=='R2_global']
    check(len(radius)==100 and all(r['double_ring_present']=='True' and int(r['double_bars'])>0 for r in radius),
          'peanut and circle radius doubling')


def locality_and_spot_checks():
    local=rows(ROOT/'results/noncircular_locality/locality_check_results.csv')
    local_summary=json.loads((ROOT/'results/noncircular_locality/locality_check_summary.json').read_text())
    check(len(local)==60,'locality sample inventory')
    for curve in ('ellipse','peanut'):
        group=[r for r in local if r['curve']==curve]
        check(len(group)==20,'locality curve samples')
        for method in ('radius','OR','mutual'):
            check(all(r[f'{method}_loc_ok']=='True' and r[f'{method}_shh_ok']=='True' and
                      r[f'{method}_closed_sup']=='True' and int(r[f'{method}_bars_close'])==1 and
                      int(r[f'{method}_bars_end'])==1 for r in group),'locality checks')
    for curve,lo,hi,tol in (('peanut',.1661840819,.1698344462,5.1e-11),
                            ('ellipse',.1942495,.2064328,1e-7)):
        vals=[float(r[f'{m}_fail_chord']) for r in local if r['curve']==curve for m in ('radius','OR','mutual')]
        check(len(vals)==60 and abs(min(vals)-lo)<tol and abs(max(vals)-hi)<tol,'locality failure range')
    check(abs(local_summary['r_loc']['ellipse']['r_loc']-.19188129)<1e-7 and
          abs(local_summary['r_loc']['peanut']['r_loc']-.16618368)<1e-7,'locality grid estimates')
    circle_control=[r for r in local if r['curve']=='circle']
    check(len(circle_control)==20 and all(int(r[f'{m}_M_end'])==512*511//2
          for r in circle_control for m in ('radius','OR','mutual')),'circle support control')

    spots=rows(ROOT/'results/smooth_curve_enlargement/spot_checks.csv')
    check(len(spots)==13050 and all(r['agrees']=='True' and r['connected']=='True'
          and r['r_conn_is_second_chord'] == 'True' for r in spots),
          'smooth-curve diagram spot checks')
    exception=rows(ROOT/'results/smooth_curve_checks/exceptional_diagrams.csv')
    check(len(exception)==123 and all(r['diagram_miss']=='True' and r['table_proxy_agrees']=='True' for r in exception),
          'exceptional smooth-curve diagrams')
    spot_keys = {(r['curve'], int(r['n']), int(r['cloud'])) for r in spots}
    exceptional_keys = {(r['curve'], int(r['n']), int(r['cloud'])) for r in exception}
    check(spot_keys.isdisjoint(exceptional_keys), 'disjoint spot checks and exceptions')
    for curve,expected in (('ellipse',2),('peanut',39)):
        group=[r for r in exception if r['curve']==curve]
        check(len({r['cloud'] for r in group})==expected and len(group)==3*expected,'exception sample counts')
        for cloud in {r['cloud'] for r in group}:
            with np.load(ROOT/f'results/smooth_curve_checks/exceptional_diagrams/{curve}_{cloud}.npz',allow_pickle=False) as z:
                check(all(len(z[f'bars_{a}'])==0 for a in ('1.25','1.5','2')),'exception saved bars')
    interp=json.loads((ROOT/'results/smooth_curve_checks/interpolation.json').read_text())['results']
    check(len(interp)==2 and all(r['max_coordinate_error']<5.4e-12 and r['max_chord_error']<4.8e-12 and
          r['changed_enlargement_classifications']==0 and r['comparisons']==3000 for r in interp),
          'interpolation checks')


def certificates():
    for result,script in (('exceptional_summary.json','check_exceptional.py'),
                          ('interpolation.json','check_interpolation.py')):
        metadata=json.loads((ROOT/'results/smooth_curve_checks'/result).read_text())
        expected=hashlib.sha256((ROOT/'code'/script).read_bytes()).hexdigest()
        check(metadata['verification_script_sha256']==expected and
              re.fullmatch(r'[0-9a-f]{64}',metadata['generation_script_sha256']) is not None,
              f'{result} script provenance')
    examples = json.loads((ROOT / 'results/small_examples_verification.json').read_text())
    checker = ROOT / 'code/verify_small_examples.py'
    check(examples['checker_sha256'] == hashlib.sha256(checker.read_bytes()).hexdigest(),
          'small-example checker provenance')
    shortcut = examples['dense_shortcut']
    check(shortcut['gap'] == '282/1000' and shortcut['betti_one'] == 2 and
          shortcut['tetrahedra'] == [[1, 2, 7, 8], [5, 6, 7, 8], [3, 4, 5, 6]] and
          shortcut['extra_edges'] == [[1, 4], [2, 3]], 'eight-point shortcut certificate')
