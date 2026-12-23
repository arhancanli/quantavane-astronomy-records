"""program 3, step 5b: the best plane over the whole sky, and how its chance depends on the way parts of a pole are counted"""
import sys, csv, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from third_core import *
from third_like import LISTS
import third_orbit as O
rng = np.random.default_rng(5); S = [d for d in load() if d['dr4'] or d['n'] == 'Sagittarius']; D = {d['n']: d for d in S}; ex = json.load(open(B + '/data/lists_extra.json')); OR = json.load(open(B + '/data/orbit_random.json')); fa = [d['n'] for d in S if d['grp'] == 'faint']
# posterior angle along the great circle; chance = the same blur turned by a random angle
A = {}
for d in S:
    P, w, X, V = draws(d, 6000, rng); x0 = pos(d, np.array([d['D']]))[0]; u, a, b = frame(x0); k = rng.choice(len(w), 300, p=w); A[d['n']] = (np.arctan2(P[k] @ b, P[k] @ a), a, b, x0)
def fr(n, nor, c): t, a, b, x = A[n]; return float((np.cos(t) * (a @ nor) + np.sin(t) * (b @ nor) >= c).mean())
def nul(L, nor, c, ns=20000):
    s = np.zeros(ns)
    for n in L:
        t, a, b, x = A[n]; ph = np.linspace(0, 2 * np.pi, 721)[:-1]; tab = ((np.cos(ph[:, None] + t[None]) * (a @ nor) + np.sin(ph[:, None] + t[None]) * (b @ nor)) >= c).mean(1); s += tab[rng.integers(0, 720, ns)]
    return s
def test(nm, L, nor=N0, c=COS): o = sum(fr(n, nor, c) for n in L); s = nul(L, nor, c); return '%-56s n=%2d count %.1f chance %.1f p=%.4f' % (nm, len(L), o, s.mean(), (s >= o - 1e-6).mean())
best = [n for n in fa if n not in LMC_RULE + ['DELVE 2']]
i = np.arange(900) + .5; z = 1 - 2 * i / 900; ph = np.pi * (1 + 5**.5) * i; NN = np.array([np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z]).T
def go(nm, L, ns, lv):
    def mx(sh):
        T = 0
        for j, n in enumerate(L): t, a, b, x = A[n]; t = t[:60] + sh[j]; T = T + ((np.cos(t)[:, None] * a + np.sin(t)[:, None] * b) @ NN.T >= COS).mean(0)
        return T.max()
    o = mx(np.zeros(len(L))); m = np.array([mx(rng.random(len(L)) * 2 * np.pi) for _ in range(ns)]); print(nm, 'best %.2f' % o, ' '.join('p(best>=%.2f)=%.4f' % (v, (m >= v - 1e-9).mean()) for v in [o] + lv), flush=True)
go('classical', CLASS, 2000, [5.5, 5.7, 5.9, 6.0]); go('faint main sample', best, 400, [9.0]); print('RESULT search')
