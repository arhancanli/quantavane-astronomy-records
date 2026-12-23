"""runs hb.analyse on every blind star, both fluxes; refuses to start before RULE.md is frozen. -> res/<label>_<kind>.json/.npz"""
import sys, os, time, glob, csv, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, hb, hb2, bg
R = bg.fetch.R; assert os.path.exists(R + '/RULE.md') and os.path.exists(R + '/RULE.sha'), 'freeze the rule first'
from bg import orb
T = bg.start(0, True); V = list(csv.DictReader(open(R + '/blind.csv'))); t00 = time.time(); print('START', time.strftime('%H:%M:%S'), flush=True)
tuned = {json.loads(l)['ctl'] for l in open(R + '/inject_tune.jsonl')}
CASES = [('none', 0, 'c'), ('right', 400, 'c'), ('right', 800, 'c'), ('right', 1600, 'c'), ('wrongphase', 1500, 'c'), ('wrongw', 1500, 'c'), ('none', 0, 's'), ('noneB', 0, 'c'), ('noneC', 0, 'c'), ('noneD', 0, 'c')]
def holdout():
    'made-up pulses in control stars that were not used for tuning, done while a download is awaited'
    for f in sorted(glob.glob(R + '/ctl/C*.npz')):
        lab = os.path.basename(f)[:5]
        if lab in tuned: continue
        D = {r['label']: r for r in V}
        for ci, (c, A, kind) in enumerate(CASES):
            rng = np.random.default_rng([int(lab[2:]), ci, 99]); o = orb(D[lab[1:]] if c in ('none', 'right', 'wrongphase', 'wrongw') else D[f'H{rng.integers(1, 101):03d}']); X, m = hb.read(f, kind)
            tr = dict(P=o['P'] + rng.normal() * o['P_e'], e=float(np.clip(o['e'] + rng.normal() * o['e_e'], .05, .93)), tp=o['tp'] + rng.normal() * o['tp_e'], w=o['w'] + rng.normal() * o['w_e'], s2=1 - rng.uniform(0, 1) ** 2, A=A, bm=rng.uniform(0, 300)); tr['shift'] = float(rng.uniform(.15, .85)) if c == 'wrongphase' else 0.; tr['dw'] = float(rng.uniform(40, 90) * rng.choice([-1, 1])) if c == 'wrongw' else 0.
            if not X or (lab, c + str(A), kind) in hdone: continue
            hdone.add((lab, c + str(A), kind)); tab = hb.table(tr['e']); s = hb.tidal(tab, 1, tr['s2'], tr['w'] + tr['dw']); s = s / np.ptp(s) * A + (A > 0) * tr['bm'] * (tab[:, 3:5] @ hb.beam(tr['w'] + tr['dw'])); X2 = [(a, t, y + s[hb.look((t - hb.T0 - tr['tp']) / tr['P'] - tr['shift'])]) for a, t, y in X]; t0 = time.time()
            try: r = hb.analyse(X2, o, nper=60, seed=ci)
            except Exception as e: r = dict(fail=repr(e)[:100])
            r = {k: v for k, v in r.items() if k[0] != '_'}; r.update(ctl=lab, case=c + str(A), kind=kind, truth=tr, sec=time.time() - t0, P=o['P'], e=o['e']); open(R + '/inject_holdout.jsonl', 'a').write(json.dumps(r, default=float) + '\n'); yield 1
CASE2 = [('pulse', 1500, 0, 0), ('pulse', 6000, 0, 0), ('eclipse', 0, 4000, .16), ('eclipse', 0, 25000, .25), ('both', 1500, 15000, .2), ('eclipse', 0, 60000, .3)]
def holdout2():
    'made-up eclipses (trapezoids at the conjunctions, second one 40% as deep) with and without a pulse, for the second-pass eclipse step'
    fn = R + '/inject_eclipse.jsonl'; have = {(d['ctl'], d['case']) for d in map(json.loads, open(fn))} if os.path.exists(fn) else set(); D = {r['label']: r for r in V}
    for f in sorted(glob.glob(R + '/ctl/C*.npz')):
        lab = os.path.basename(f)[:5]; o = orb(D[lab[1:]])
        if o['P'] > 20: continue
        for ci, (c, A, dep, dur) in enumerate(CASE2):
            if (lab, f'{c}{A}_{dep}') in have: continue
            rng = np.random.default_rng([int(lab[2:]), ci, 5]); X, m = hb.read(f, 'c'); tab = hb.table(o['e']); s2 = rng.uniform(.75, 1); s = hb.tidal(tab, 1, s2, o['w']); s = s / np.ptp(s) * A; nu = np.degrees(np.arctan2(tab[:, 4], tab[:, 3])); ph = (np.arange(hb.NG) + .5) / hb.NG - .5
            for q, k in ((90, 1.), (270, .4)): c0 = ph[np.argmin(np.abs((nu - q + o['w'] + 180) % 360 - 180))]; x = np.abs((ph - c0 + .5) % 1 - .5) * o['P'] / (dur / 2); s = s - k * dep * np.clip((1 - x) / .5, 0, 1)
            X2 = [(a, t, y + s[hb.look((t - hb.T0 - o['tp']) / o['P'])]) for a, t, y in X]; t0 = time.time()
            try: r = hb2.analyse(X2, o, nper=60, seed=ci)
            except Exception as e: r = dict(fail=repr(e)[:100])
            r = {k: v for k, v in r.items() if k[0] != '_'}; r.update(ctl=lab, case=f'{c}{A}_{dep}', kind='c', truth=dict(A=A, dw=0, shift=0, s2=s2), sec=time.time() - t0, P=o['P'], e=o['e']); open(fn, 'a').write(json.dumps(r, default=float) + '\n'); yield 1
hdone = {(d['ctl'], d['case'], d['kind']) for d in map(json.loads, open(R + '/inject_holdout.jsonl'))} if os.path.exists(R + '/inject_holdout.jsonl') else set(); import itertools; H = itertools.chain(holdout2(), holdout()); hold = True
while time.time() - t00 < 5000:
    todo = [r for r in V if not os.path.exists(f"{R}/res2/{r['label']}.done")]
    if not todo: break
    go = [r for r in todo if os.path.exists(f"{R}/lc/{r['label']}.npz")]
    if not go:
        if hold: hold = next(H, 0) == 1; continue
        if not any(t.is_alive() for t in T): break
        time.sleep(3); continue
    r = go[0]; o = orb(r); t0 = time.time()
    for mod, dr in ((hb, 'res'), (hb2, 'res2')):
        if os.path.exists(f"{R}/{dr}/{r['label']}.done"): continue
        for kind in 'cs':
            X, m = hb.read(f"{R}/lc/{r['label']}.npz", kind)
            try: d = mod.analyse(X, o, nper=100, seed=int(r['label'][1:]), full=True) if X else dict(fail='no light curve')
            except Exception as e: d = dict(fail=repr(e)[:150])
            np.savez_compressed(f"{R}/{dr}/{r['label']}_{kind}.npz", **{k: v for k, v in d.items() if k[0] == '_'}); d = {k: v for k, v in d.items() if k[0] != '_'}; d.update(label=r['label'], kind=kind, used=m['used'], nsec=m['nsec']); json.dump(d, open(f"{R}/{dr}/{r['label']}_{kind}.json", 'w'), default=float)
        open(f"{R}/{dr}/{r['label']}.done", 'w').write(time.strftime('%H:%M:%S'))
    print(r['label'], 'ok %.0fs' % (time.time() - t0), flush=True)
print('RESULT analysed', len(glob.glob(R + '/res2/*.done')), time.strftime('%H:%M:%S'), flush=True)
