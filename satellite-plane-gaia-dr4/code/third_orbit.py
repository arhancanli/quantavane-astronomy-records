"""program 3, step 2: own membership probability in the LMC family from orbits (Milky Way and LMC both move; satellites are test particles),
and the effect of the cut itself: the same rule applied to random directions of motion."""
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from third_core import *
from scipy.special import erf
G = 4.30091e-6; GYR = 1.02271       # kpc (km/s)^2 / Msun ; 1 km/s = 1.02271 kpc/Gyr
S = load(); S = [d for d in S if d['dr4'] or d['n'] == 'Sagittarius']
LM = next(d for d in S if d['n'] == 'LMC')
def halo(M200, c, r):
    r200 = (M200 * G * 2 / (100 * .07**2))**(1 / 3); rs = r200 / c; m = np.log(1 + c) - c / (1 + c); x = r / rs; return M200 * (np.log(1 + x) - x / (1 + x)) / m, rs, m
def acc_mw(X, M200):
    r = np.sqrt((X**2).sum(-1)) + 1e-3; Mh = halo(M200, 12., r)[0]; a = -(G * Mh / r**3 + G * 5e9 / (r * (r + .5)**2))[..., None] * X
    z = X[..., 2]; B1 = np.sqrt(z**2 + .28**2); D = ((X[..., :2]**2).sum(-1) + (3. + B1)**2)**1.5; g = -G * 5.5e10 / D
    a[..., 0] += g * X[..., 0]; a[..., 1] += g * X[..., 1]; a[..., 2] += g * z * (3. + B1) / B1; return a
def aL(M): return 9.5 * (M / 1e11)**.6       # Hernquist scale: about 1.7e10 inside 8.7 kpc
def acc_l(d, M, a): r = np.sqrt((d**2).sum(-1)) + 1e-3; return -(G * M / (r * (r + a)**2))[..., None] * d
def rho(M200, r): m, rs, k = halo(M200, 12., r); x = r / rs; return M200 / (4 * np.pi * rs**3 * k) / (x * (1 + x)**2)
def friction(dx, dv, M, M200):
    r = np.sqrt((dx**2).sum(-1)); v = np.sqrt((dv**2).sum(-1)); s = 130.; X = v / (2**.5 * s); from_erf = erf(X)
    return -(4 * np.pi * G**2 * M * rho(M200, r) * np.log(1 + (r / 25.)) * (from_erf - 2 * X / np.pi**.5 * np.exp(-X**2)) / v**3)[..., None] * dv
def run(X, V, XL, VL, ML, M200, T=3.0, dt=.004):
    """X,V (n,k,3) satellites for n draws; LMC (n,3). backwards. returns share of time bound, bound at the end and at r_LMC max, closest approach"""
    n = len(X); a = aL(ML); x, v = X.copy(), V.copy(); xl, vl = XL.copy(), VL.copy(); xm, vm = np.zeros((n, 3)), np.zeros((n, 3)); h = -dt * GYR
    def A(x, xl, xm, vl, vm):
        sl = xl - xm; al = acc_mw(sl, M200) + friction(sl, vl - vm, ML, M200)
        am = acc_l(xm - xl, ML, a); at = np.stack([acc_l(x[:, q] - xl, ML, a) for q in range(x.shape[1])], 1)
        return acc_mw(x - xm[:, None], M200) + at, al, am
    ax, al, am = A(x, xl, xm, vl, vm); bnd = np.zeros(X.shape[:2]); dmin = np.full(X.shape[:2], 1e9); ns = int(T / dt); far = 0; tid = np.zeros(X.shape[:2])
    E0 = None; b_at = {}
    for i in range(ns + 1):
        d = np.sqrt(((x - xl[:, None])**2).sum(-1)); u2 = ((v - vl[:, None])**2).sum(-1); E = .5 * u2 - G * ML[:, None] / (d + a[:, None]); b = E < 0
        if i == 0: E0 = b
        bnd += b; dmin = np.minimum(dmin, d)
        if i in (int(1.0 / dt), int(2.0 / dt), ns): b_at[round(i * dt, 1)] = b.copy();
        if i == ns: break
        v += h / 2 * ax; vl += h / 2 * al; vm += h / 2 * am; x += h * v; xl += h * vl; xm += h * vm; ax, al, am = A(x, xl, xm, vl, vm); v += h / 2 * ax; vl += h / 2 * al; vm += h / 2 * am
    return E0, b_at, bnd / (ns + 1), dmin, np.sqrt(((xl - xm)**2).sum(-1))
if __name__ == '__main__':
    mode = sys.argv[1]; n = int(sys.argv[2]); seed = 5; rng = np.random.default_rng(seed); L = [d for d in S if d['n'] != 'LMC']
    res = {}
    for ML0, MW in ((1.5e11, 1.0e12), (1.0e11, 1.0e12), (2.0e11, 1.0e12), (1.5e11, 1.4e12)) if mode == 'data' else ((1.5e11, 1.0e12),):
        PL, w, XL, VL = draws(LM, n, rng); ML = np.full(n, ML0); X = np.zeros((n, len(L), 3)); V = np.zeros_like(X); W = np.zeros((n, len(L))); Q = np.zeros((n, len(L)))
        for j, d in enumerate(L):
            if mode == 'data':
                p, w, x, v = draws(d, n * 4, rng); k = rng.choice(len(w), n, p=w); X[:, j], V[:, j] = x[k], v[k]
            else:
                D = np.abs(rng.normal(d['D'], d['eD'], n)); x = pos(d, D); u, a, b = frame(x); g = rng.normal(0, ST, (n, 3)); X[:, j] = x; V[:, j] = g[:, :1] * u + g[:, 1:2] * a + g[:, 2:] * b
            Q[:, j] = pole(X[:, j], V[:, j]) @ N0
        E0, bat, fb, dm, rl = run(X, V, XL, VL, ML, MW)
        print('LMC %.1e MW %.1e : LMC distance 4 Gyr ago median %.0f kpc' % (ML0, MW, np.median(rl)))
        if mode == 'data':
            for j, d in enumerate(L): res.setdefault(d['n'], []).append([round(float(E0[:, j].mean()), 3)] + [round(float(bat[t][:, j].mean()), 3) for t in bat] + [round(float(np.median(dm[:, j])), 1), round(float((fb[:, j] > .5).mean()), 3)])
        else:
            for j, d in enumerate(L):
                inc = Q[:, j] >= COS; o = {'p0': float(inc.mean())}
                for t in bat: f = bat[t][:, j]; o['flag%s' % t] = float(f.mean()); o['p_surv%s' % t] = float((inc & ~f).sum() / max((~f).sum(), 1))
                fl = fb[:, j] > .5; o['flagT'] = float(fl.mean()); o['p_survT'] = float((inc & ~fl).sum() / max((~fl).sum(), 1)); res[d['n']] = o
    json.dump(res, open(B + '/data/orbit_%s.json' % mode, 'w'), indent=0)
    if mode == 'data':
        print('name: [bound now, 1, 2, 3, 4 Gyr ago, closest approach] for four mass pairs; shown if any > 0.03')
        for k, r in res.items():
            if max(max(x[1:5]) for x in r) > .03: print('%-16s' % k, r)
    else:
        a = [d for d in L if d['grp'] == 'faint' and d['n'] not in LMC_RULE]
        print('random orbits, faint non-family: chance %.2f, after the cut (bound 1/2/3/4 Gyr ago) %s, mean flagged %.3f' % (sum(res[d['n']]['p0'] for d in a), [round(sum(res[d['n']]['p_surv%s' % t] for d in a), 2) for t in ('1.0', '2.0', '3.0', 'T')], np.mean([res[d['n']]['flag3.0'] for d in a])))
    print('RESULT orbit', mode, len(res))
