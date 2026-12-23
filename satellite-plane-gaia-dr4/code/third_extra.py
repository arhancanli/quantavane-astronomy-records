"""program 3, step 5: chance with errors for each list, cone size, search over the sphere, independent normals, thickening of the classical sheet"""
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
print('--- chance with the real errors, each family list (last number: chance after the same orbit cut on random orbits)')
al = dict(LISTS); al.update(ex['lists']); al['first run 34'] = LISTS['Erkal+Belokurov 2020, Patel 2020 all, the rule (6)'] + ['Bootes V', 'Draco III']
for nm, out in al.items(): L = [n for n in fa if n not in out]; print(test(nm, L), '| %.1f' % sum(OR[n]['p_survT'] for n in L))
print('--- cone size: classical | own best faint 35 | normal 169.3,-2.8'); best = [n for n in fa if n not in LMC_RULE + ['DELVE 2']]
for q in (15, 20, 25, 30, 36.87, 45): c = np.cos(np.radians(q)); print('  %5.1f deg' % q, test('classical', CLASS, N0, c)[56:], '|', test('faint', best, N0, c)[56:])
print('--- normals not made from the ten')
def plane(X): X = X - X.mean(0); return np.linalg.svd(X)[2][2]
XF = np.array([A[n][3] for n in best]); nf = plane(XF); nf = nf if nf @ N0 > 0 else -nf; XC = np.array([A[n][3] for n in CLASS]); nc = plane(XC); nc = nc if nc @ N0 > 0 else -nc
print('  normal of the positions of the 35 faint ones (l,b)=(%.0f,%.0f), %.0f deg from the published' % (*lb(nf), np.degrees(np.arccos(nf @ N0)))); print(' ', test('classical poles round it', CLASS, nf)); print('  normal of the ten classical positions (%.0f,%.0f)' % lb(nc)); print(' ', test('classical poles round it', CLASS, nc)); print(' ', test('classical without LMC round the LMC pole', [n for n in CLASS if n != 'LMC'], None if False else (lambda t, a, b, x: np.cos(np.median(t)) * a + np.sin(np.median(t)) * b)(*A['LMC']))); print(' ', test('own 35 round the LMC pole', best, (lambda t, a, b, x: np.cos(np.median(t)) * a + np.sin(np.median(t)) * b)(*A['LMC'])))
i = np.arange(900) + .5; z = 1 - 2 * i / 900; ph = np.pi * (1 + 5**.5) * i; NN = np.array([np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z]).T
def search(nm, L, ns=600):
    def mx(sh):
        T = 0
        for j, n in enumerate(L): t, a, b, x = A[n]; t = t[:50] + sh[j]; T = T + ((np.cos(t)[:, None] * a + np.sin(t)[:, None] * b) @ NN.T >= COS).mean(0)
        return T
    o = mx(np.zeros(len(L))); m = np.array([mx(rng.random(len(L)) * 2 * np.pi).max() for _ in range(ns)]); print('  search over the sphere, %-12s best %.1f at (%.0f,%.0f); chance best %.1f; p=%.3f' % (nm, o.max(), *lb(NN[o.argmax()]), m.mean(), (m >= o.max()).mean()))
search('classical', CLASS); search('classical without LMC', [n for n in CLASS if n != 'LMC']); search('own faint 35', best, 300)
print('--- thickness of the classical sheet over the next 1 Gyr (ten + SMC)')
r = next(r for r in csv.DictReader(open(B + '/data/lvdb_used.csv')) if r['key'] == 'smc'); smc = dict(n='SMC', ra=F(r['ra']), dec=F(r['dec']), D=F(r['distance']), eD=1., v=F(r['vlos_systemic']), ev=1., pm=np.array([F(r['pmra']), F(r['pmdec'])]), e=np.array([.03, .03]), rho=0.)
print('  SMC motion used', smc['pm'], smc['D'], smc['v']); L = [D[n] for n in CLASS if n != 'LMC'] + [smc]; n = 300; ML = np.full(n, 1.5e11); a = O.aL(ML); _, w, XL, VL = draws(D['LMC'], n, rng)
def fwd(rand):
    X = np.zeros((n, len(L), 3)); V = np.zeros_like(X)
    for j, d in enumerate(L):
        if rand: x = pos(d, np.abs(rng.normal(d['D'], d['eD'], n))); u, p, q = frame(x); g0 = draws(d, n, rng); t0 = vt(g0[2], g0[3]); rr = (g0[3] * (g0[2] / np.linalg.norm(g0[2], axis=1)[:, None])).sum(1); f = rng.random(n) * 2 * np.pi; X[:, j] = x; V[:, j] = rr[:, None] * u + t0[:, None] * (np.cos(f)[:, None] * p + np.sin(f)[:, None] * q)
        else: P, w, x, v = draws(d, 4 * n, rng); k = rng.choice(len(w), n, p=w); X[:, j], V[:, j] = x[k], v[k]
    x, v, xl, vl, xm, vm = X, V, XL.copy(), VL.copy(), np.zeros((n, 3)), np.zeros((n, 3)); h = .004 * O.GYR; M2 = 1.0e12; H_ = []
    def acc(): 
        sl = xl - xm; return O.acc_mw(x - xm[:, None], M2) + np.stack([O.acc_l(x[:, q] - xl, ML, a) for q in range(x.shape[1])], 1), O.acc_mw(sl, M2) + O.friction(sl, vl - vm, ML, M2), O.acc_l(xm - xl, ML, a)
    ax = acc()
    for i in range(251):
        if i % 10 == 0:
            Y = np.concatenate([x, xl[:, None]], 1); Y = Y - Y.mean(1, keepdims=True); s = np.linalg.svd(Y, compute_uv=False); H_.append([s[:, 2] / 11**.5, s[:, 2] / s[:, 0]])
        v = v + h / 2 * ax[0]; vl = vl + h / 2 * ax[1]; vm = vm + h / 2 * ax[2]; x = x + h * v; xl = xl + h * vl; xm = xm + h * vm; ax = acc(); v = v + h / 2 * ax[0]; vl = vl + h / 2 * ax[1]; vm = vm + h / 2 * ax[2]
    return np.array(H_)
for nm, R in (('real motions', fwd(False)), ('random directions', fwd(True))):
    q = np.median(R[:, 0] / R[0, 0], 0); print('  %-18s rms height now %.1f kpc c/a %.2f | median ratio over 1 Gyr %.2f (16-84 %.2f-%.2f, 5 percent %.2f) | height ratio at 0.3, 0.5, 1 Gyr %.2f %.2f %.2f | c/a at 1 Gyr %.2f' % (nm, np.median(R[0, 0]), np.median(R[0, 1]), np.median(q), *np.percentile(q, [16, 84, 5]), *[np.median(R[k, 0] / R[0, 0]) for k in (7, 12, 25)], np.median(R[25, 1])))
print('RESULT extra', len(S))
