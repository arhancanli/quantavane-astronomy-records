"""extra.py : (1) tide refitted with the eclipse phases masked; (2) harmonic test and the same test on shifted combs; (3) orientation and control statistics; (4) sample sizes. -> paper/extra.json"""
import sys, os, json, csv; P0 = os.path.dirname(os.path.abspath(__file__)); H = os.path.dirname(P0); sys.path.insert(0, P0); sys.path.insert(0, H + '/code')
import numpy as np, analyse as A, summary as S, hb_test as T
out = {}; D = json.load(open(P0 + '/stars.json')); R = {}
import glob
for f in [H + '/results/new.jsonl'] + sorted(glob.glob(H + '/results/full/*.jsonl')): R.update({(j := json.loads(l))['id']: j for l in open(f)})
def masked(r, v, ecl):
    z = np.load(f"{H}/data/lc/{r['id']}.npz"); t, y, sec = z['t'], z[v['nm']].astype(float), z['sec']; ph = ((t - v['T0']) / v['P'] + .5) % 1 - .5; q = np.ones(len(t), bool)
    for x, d, h in ecl: q &= np.abs((ph - x + .5) % 1 - .5) > max(h, .01) + 1 / 24 / v['P']
    F = T.Fit(t[q], y[q], sec[q], r['e'], r['w']); f, c, *_ = F.f(v['P'], v['T0'], True); Hh = np.hypot(c[2], c[3]); wf = np.degrees(.5 * np.arctan2(-c[3], c[2])) % 180; return dict(ratio=float((c[1] + Hh) / (v['S'] * 1e-6)), dw=float((wf - r['w'] + 90) % 180 - 90), F=float(f))
def comb(t, g, sec, P, T0, dl):
    s = 1.4826 * np.median(np.abs(g - np.median(g))); g = np.clip(g, -5 * s, 5 * s); g = g - g.mean(); tau = t - T0; nmx = int(min(9.5 * P, 120)); n = np.arange(4, nmx) + dl; fr = np.arange(2, nmx + 1, .1); am = lambda f, k=slice(None): np.mean(g[k] * np.exp(-2j * np.pi * f / P * tau[k])) * 2
    A_ = np.array([abs(am(f)) for f in fr]); An = np.array([abs(am(f)) for f in n]); sc = [sec == x for x in np.unique(sec) if (sec == x).sum() > 80]; best = []
    for i, f in enumerate(n):
        o = np.abs(fr - f); d = np.abs((fr - dl + .5) % 1 - .5); loc = np.median(A_[(o < 3.5) & (d > .15)]); nb = max([An[j] for j in (i - 1, i + 1) if 0 <= j < len(An)])
        if An[i] < 5 * loc or An[i] < 2 * nb: continue
        z = np.array([am(f, k) for k in sc]); co = abs(z.sum()) / np.abs(z).sum()
        if co >= .9 and len(z) >= 2: best.append((round(float(An[i] / loc), 1), round(float(f), 2), round(float(An[i] * 1e6)), round(float(co), 3), len(z)))
    return sorted(best, reverse=True)
false = tot = 0
for o in D:
    r = R[o['id']]; v = S.verdict(r); q = out[o['id']] = {}
    if o['ecl']: q['mask'] = masked(r, v, o['ecl'])
    t, ph, g, m, sec, seg, F, full, tide, c = A.fold(r, v); k = np.abs(ph) > max(.08, .8 * v['wid'])
    for x, d, h in o['ecl']: k &= np.abs((ph - x + .5) % 1 - .5) > h / 2 + .015
    if k.sum() < 200: continue
    q['harm'] = comb(t[k], g[k], sec[k], v['P'], v['T0'], 0.)
    if o['eye'][:3] == 'yes': fa = [bool(comb(t[k], g[k], sec[k], v['P'], v['T0'], dl)) for dl in (.2, .35, .5, .65, .8)]; false += sum(fa); tot += len(fa)
out['_harm_false'] = [false, tot]
V = [(r, S.verdict(r)) for r in R.values()]; ok = [(r, v) for r, v in V if v and v['ok']]; big = [(r, v) for r, v in ok if v['s2i'] > .25]; dw = np.array([v['dw'] for r, v in big]); out['_orient'] = dict(ok=len(ok), agree=sum(v['wok'] for r, v in ok), big=len(big), big30=int((np.abs(dw) < 30).sum()), absdw=[float(x) for x in dw])
K = [json.loads(l) for l in open(H + '/results/known.jsonl')]; SC = [json.loads(l) for l in open(H + '/results/scramble.jsonl')]; f = lambda L: [len(L), sum(1 for r in L if S.verdict(r)), sum(1 for r in L if (v := S.verdict(r)) and v['ok']), sum(1 for r in L if (v := S.verdict(r)) and v['ok'] and v['wok'])]
out['_new'], out['_known'], out['_scr'] = f(list(R.values())), f(K), f(SC); out['_sample'] = dict(orbits=sum(1 for _ in open(H + '/data/dr4_targets.csv')) - 1, good=len(A.Q), unlisted100=sum(1 for q in A.Q.values() if not q['known'] and float(q['S_ppm']) > 100), minS=min(r['S_pred'] for r in R.values()), types={k: sum(1 for q in A.Q.values() if q['type'] == k) for k in {q['type'] for q in A.Q.values()}})
json.dump(out, open(P0 + '/extra.json', 'w'))
for o in D:
    q = out[o['id']]
    if 'mask' in q or q.get('harm'): print(o['id'], o['cls0'], o['eye'][:8], 'P%.1f' % o['P'], 'depth/pp', [round(x[1] / o['pp'], 1) for x in o['ecl']], {k: round(x, 2) for k, x in q.get('mask', {}).items()}, 'dw0 %.0f' % o['dw'], (q.get('harm') or [])[:3])
print({k: (x if k != '_orient' else {a: b for a, b in x.items() if a != 'absdw'}) for k, x in out.items() if k[0] == '_'}, 'MAD dw', 1.4826 * np.median(np.abs(dw)))
