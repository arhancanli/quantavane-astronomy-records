"""program 3, step 1: poles, count in the cone, own chance with the same positions, errors and hidden zone"""
import sys, csv, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from third_core import *
rng = np.random.default_rng(11); S = load()
tab = {r['galaxy']: r for r in csv.DictReader(open(B + '/data/table_program1.csv'))}
def key(n):
    w = n.split(); ro = {'I': '1', 'II': '2', 'III': '3', 'IV': '4', 'V': '5', 'VI': '6'}
    if w[-1] in ro: w[-1] = ro[w[-1]]
    k = '_'.join(w).lower(); return k if k in tab else k + '_1'
N = 6000; sep = []; T = []
for d in S:
    P, w, X, V = draws(d, N, rng); q = P @ N0; m = (P * w[:, None]).sum(0); d['X'] = pos(d, np.array([d['D']]))[0]; d['p'] = reach(d['X'])
    d['in'] = float(w[q >= COS].sum()); d['ct'] = float(w[q <= -COS].sum()); d['ang'] = float(np.degrees(np.arccos((q * w).sum()))); d['fam'] = d['n'] in LMC_RULE
    dm = m / np.linalg.norm(m); d['spread'] = float(np.degrees(np.sqrt((w * np.arccos(np.clip(P @ dm, -1, 1))**2).sum()))); d['lb'] = lb(dm)
    if key(d['n']) in tab:
        r = tab[key(d['n'])]; L = nvec(float(r['l_pole']), float(r['b_pole'])); sep.append((float(np.degrees(np.arccos(np.clip(L @ dm, -1, 1)))), d['n'], d['spread']))
    T.append(dict(n=d['n'], grp='LMCfam' if d['fam'] else d['grp'], rg=round(d['rg'], 1), l=round(d['lb'][0], 1), b=round(d['lb'][1], 1), spread=round(d['spread'], 1), ang=round(d['ang'], 1), inplus=round(d['in'], 3), inminus=round(d['ct'], 3), p0=round(d['p'], 3), novl=d['novl'], dr4=d['dr4']))
json.dump(T, open(B + '/data/poles_ref.json', 'w'), indent=0)
print('objects', len(S), 'matched with table of program 1', len(sep)); print('largest differences from the program 1 poles (deg, name, spread):', [(round(a, 1), n, round(s, 1)) for a, n, s in sorted(sep, reverse=True)[:7]])
cl = [d for d in S if d['grp'] == 'classical']; fa = [d for d in S if d['grp'] == 'faint' and not d['fam'] and d['dr4']]; fm = [d for d in S if d['fam']]
print('classical', len(cl), 'faint', len(fa), 'family', len(fm)); print('classical in cone:', [(d['n'], round(d['in'], 2)) for d in cl])
# chance with errors: true orbit isotropic at the true place, noise as in DR4, analysed as the data
def null(L, ns, rng, m=400):
    tot = np.zeros(ns); tm = np.zeros(ns); hard = np.zeros(ns)
    for d in L:
        C = cov(d['e'], d['rho']); D = np.abs(rng.normal(d['D'], d['eD'], ns)); X = pos(d, D); u, a, b = frame(X); g = rng.normal(0, ST, (ns, 3)); V = g[:, :1] * u + g[:, 1:2] * a + g[:, 2:] * b
        p, vl = obs(d, D, V); p = p + rng.multivariate_normal([0, 0], C, ns); vl = vl + rng.normal(0, d['ev'] if not d['novl'] else 0., ns);
        if d['novl']: vl = np.full(ns, d['v'])
        z = rng.multivariate_normal([0, 0], C, m); Dd = np.abs(rng.normal(d['D'], d['eD'], m)); zv = rng.normal(0, d['ev'], m); r, e, n = base(d); Xd = pos(d, Dd); ud = Xd / np.linalg.norm(Xd, axis=1)[:, None]
        for i0 in range(0, ns, 1000):
            q = p[i0:i0 + 1000, None, :] + z[None]; vv = vl[i0:i0 + 1000, None] + zv[None]
            VV = vv[..., None] * r + K * Dd[None, :, None] * (q[..., :1] * e + q[..., 1:] * n) + SUN
            Lz = np.cross(Xd[None], VV); ln = np.linalg.norm(Lz, axis=-1); c = (Lz @ N0) / ln; t = ln / np.linalg.norm(Xd, axis=1)[None]
            w = np.exp(-t**2 / 2 / ST**2) + 1e-300; w /= w.sum(1, keepdims=True); f = (w * (c >= COS)).sum(1); tot[i0:i0 + 1000] += f; tm[i0:i0 + 1000] += (w * (c <= -COS)).sum(1); hard[i0:i0 + 1000] += f > .5
    return tot, tm, hard
for nm, L in (('classical 10', cl), ('faint', fa), ('faint + family', fa + fm), ('classical without LMC', [d for d in cl if d['n'] != 'LMC']), ('classical without LMC, Carina, Fornax', [d for d in cl if d['n'] not in ('LMC', 'Carina', 'Fornax')])):
    o = sum(d['in'] for d in L); ot = sum(d['ct'] for d in L); hh = sum(d['in'] > .5 for d in L); a, b, h = null(L, 8000, rng)
    pp = np.array([d['p'] for d in L]); uu = (rng.random((200000, len(L))) < pp).sum(1)
    print('%-38s n=%2d +cone %.2f chance %.2f+-%.2f p=%.4f | flat circles, no rounding P(N>=obs) %.4f, P(N>=ceil) %.4f, hard count %d p=%.4f | -cone %.2f p=%.3f | both %.2f chance %.2f p=%.4f' % (nm, len(L), o, a.mean(), a.std(), (a >= o - 1e-9).mean(), ((uu >= np.floor(o)).mean() * (np.ceil(o) - o) + (uu >= np.ceil(o)).mean() * (1 - np.ceil(o) + o)), (uu >= np.ceil(o)).mean(), hh, (h >= hh).mean(), ot, (b >= ot).mean(), o + ot, (a + b).mean(), ((a + b) >= o + ot).mean()))
