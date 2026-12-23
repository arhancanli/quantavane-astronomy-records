"""third pass (alias repair) on all stars; then hold-out injections with the repaired code"""
import sys, os, time, glob, csv, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, hb3 as hb, bg, rule; from bg import orb
R = bg.fetch.R; V = {r['label']: r for r in csv.DictReader(open(R + '/blind.csv'))}; Q = {r['label']: r for r in csv.DictReader(open(R + '/logs/result_pass2.csv'))}; t00 = time.time(); S = {'PULSE AT PREDICTED TIME': 'PRED', 'PULSE AT OTHER PHASE': 'OTHER', 'NO PULSE': 'NO', 'UNCLEAR': 'UNCL'}
L = list(V); print('START', len(L), flush=True)
for l in L:
    if os.path.exists(f'{R}/res3/{l}_s.json'): continue
    D = []
    for kind in 'cs':
        X, m = hb.read(f'{R}/lc/{l}.npz', kind); d = hb.analyse(X, orb(V[l]), nper=100, seed=int(l[1:]), full=True); np.savez_compressed(f'{R}/res3/{l}_{kind}.npz', **{k: v for k, v in d.items() if k[0] == '_'}); d = {k: v for k, v in d.items() if k[0] != '_'}; d.update(label=l, kind=kind, used=m['used'], nsec=m['nsec']); json.dump(d, open(f'{R}/res3/{l}_{kind}.json', 'w'), default=float); D.append(d)
    v = rule.combine(*D); d = D[v[2] == 's']; print(l, S[Q[l]['verdict']], '->', S[v[0]], v[1][:90], '| T %.0f/%.0f n99 %.0f off %.3f any %.2f dw %.0f A %.0f' % (d['Tpred_tot'], d['Tany_tot'], d['n99'], d['off'], d['any_off'], d['dw'], d['amp']), '| depth', ' '.join('S%s %.2f' % (k, x[0]) for k, x in D[1]['amp_sec'].items()), flush=True)
print('RESULT third pass done', flush=True); src = open(R + '/run_blind.py').read(); a, b = src.index('tuned ='), src.index('CASE2'); c = src.index('hdone = {'); V = list(V.values()); hold = True
exec(src[a:b]); hdone = {(d['ctl'], d['case'], d['kind']) for d in map(json.loads, open(R + '/inject_holdout.jsonl'))}
for _ in holdout():
    if time.time() - t00 > 1500: break
print('RESULT holdout', time.strftime('%H:%M:%S'), flush=True)
