"""First program: positions only; a fixed grid of outer periods, eccentricities and phases on top of place, proper motion, parallax and two harmonics of the known inner period.
Then the test of the inner orbit (called R in the paper) that we no longer trust. usage: python first_program.py   (about two minutes)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import rows, save, S1, S2, brentq, MJ
import numpy as np
from scipy.optimize import minimize
GAIA = {(r['source_id'], r['column']): r['value'] for r in rows('gaia_archive_rows.csv') if r['table'] == 'gaiadr4.nss_two_body_orbit'}
STAR = {S1: dict(plx=6.922, M1=.75, Mb=.99), S2: dict(plx=7.024, M1=.71, Mb=.96)}               # masses this program used
def load(star):
    T = {}; out = []
    for r in rows('positions_%s.csv' % star): T.setdefault(r['transit_id'], []).append(r)
    for g in T.values():
        w, e, u, psi = [np.array([float(r[k]) for r in g]) for k in ('centroid_pos_al', 'centroid_pos_error_al', 'used_by_agis_al', 'scan_pos_angle')]
        ok = (u > 0) & np.isfinite(w) & np.isfinite(e) & (e > 0) & np.isfinite(psi)
        if ok.sum() < 2: continue
        m = np.median(w[ok]); s = max(1.4826*np.median(abs(w[ok]-m)), np.median(e[ok])); ok &= abs(w-m) < 5*s; q = 1/e[ok]**2; p = np.radians(psi[ok])
        out.append((float(g[0]['time_days'])/365.25, np.arctan2((q*np.sin(p)).sum(), (q*np.cos(p)).sum()), float(g[0]['parallax_factor_al']), np.average(w[ok], weights=q), q.sum()**-.5))
    x = np.array(sorted(out)); return dict(t=x[:, 0], psi=x[:, 1], pf=x[:, 2], w=x[:, 3], e=x[:, 4])
def base(S, pin=None, nh=0):
    s, c, t = np.sin(S['psi']), np.cos(S['psi']), S['t']; B = [s, c, S['pf'], t*s, t*c]
    for h in range(1, nh+1): f = 2*np.pi*h*t*365.25/pin; B += [np.sin(f)*s, np.cos(f)*s, np.sin(f)*c, np.cos(f)*c]
    return np.array(B).T
def kep(t, P, e, ph):
    M = 2*np.pi*(t/P-ph); E = M+e*np.sin(M)
    for _ in range(15): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(E)-e, np.sqrt(1-e*e)*np.sin(E)
F = np.arange(1/3000., 1/200., 1/(8*5.5*365.25)); GRID = np.array([(1/(x*365.25), e, j/n) for x in F for e, n in ((0., 1), (.3, 8), (.6, 12), (.8, 16)) for j in range(n)])
def cols(S, P, e, ph): X, Y = kep(S['t'], P, e, ph); s, c = np.sin(S['psi']), np.cos(S['psi']); return np.array([X*s, Y*s, X*c, Y*c]).T   # B, G, A, F
class Search:
    def __init__(o, S, pin):
        o.S = S; B = base(S, pin, 2)/S['e'][:, None]; U, sv, _ = np.linalg.svd(B/np.linalg.norm(B, axis=0), full_matrices=False); o.Q = U[:, sv > 1e-6*sv[0]]; y = S['w']/S['e']; o.r = y-o.Q@(o.Q.T@y); o.dof = len(y)-o.Q.shape[1]; O = []
        for g in GRID: a = cols(S, *g)/S['e'][:, None]; a = a-o.Q@(o.Q.T@a); u, sv, _ = np.linalg.svd(a, full_matrices=False); u[:, sv < 1e-2*sv[0]] = 0; O.append(u.T)
        o.O = np.array(O, np.float32)
    def search(o, R):
        """best gain in chi2 of each row of R over the grid"""
        R = np.atleast_2d(R).astype(np.float32); b = np.zeros(len(R)); a = np.zeros(len(R), int)
        for i in range(0, len(GRID), 500): g = ((o.O[i:i+500].reshape(-1, R.shape[1])@R.T).reshape(-1, 4, len(R))**2).sum(1); j = g.argmax(0); v = g[j, np.arange(len(R))]; u = v > b; b[u] = v[u]; a[u] = j[u]+i
        return a, b
    def at(o, p): a = cols(o.S, *p)/o.S['e'][:, None]; a = a-o.Q@(o.Q.T@a); C = np.linalg.pinv(a.T@a, rcond=1e-8); x = C@(a.T@o.r); return float(x@(a.T@o.r)), x, C, a
    def refine(o, j):
        g = GRID[j]; best = None
        for e0 in {float(np.clip(g[1], .02, .85)), .1}:
            z = [np.log(g[0]), np.arctanh(e0/.95), g[2]]; r = minimize(lambda q: -o.at((np.exp(q[0]), abs(np.tanh(q[1]))*.95, q[2]))[0], z, method='Nelder-Mead', options=dict(maxiter=600, xatol=1e-4, fatol=1e-3, initial_simplex=np.array([z]*4)+np.vstack([np.zeros(3), np.diag([.08, .15, .05])])))
            if best is None or r.fun < best.fun: best = r
        return np.exp(best.x[0]), abs(np.tanh(best.x[1]))*.95, best.x[2] % 1
def a0(x): B, G, A, F_ = x; u = (A*A+B*B+F_*F_+G*G)/2; v = A*G-B*F_; return np.sqrt(u+np.sqrt(max(u*u-v*v, 0)))
def incl(x): B, G, A, F_ = x; return np.degrees(np.arccos(np.clip((A*G-B*F_)/a0(x)**2, -1, 1)))
def slope(f, x): return np.array([(f(x+h)-f(x-h))/(2e-3*a0(x)) for h in np.eye(4)*1e-3*a0(x)])
def body(a, plx, P, Mb): f = (a/plx)**3/P**2; return brentq(lambda m: m**3/(Mb+m)**2-f, 1e-9, 50)
MG = lambda m: np.interp(m, [.08, .1, .15, .23, .37, .44, .50, .57, .63, .70, .73, .82, .87, .94, .98, 1.02, 1.08, 1.18, 1.33, 1.6], [19, 16.5, 13.6, 11.5, 10.1, 9.3, 8.8, 8.2, 7.6, 6.9, 6.6, 6.0, 5.55, 5.1, 4.76, 4.5, 4.24, 3.95, 3.37, 2.5])   # rough table: mass, absolute G
light = lambda m: 10**(-.4*MG(m)); out = {}
for s, h in STAR.items():
    S = load(s); g = lambda k: float(GAIA[(s, k)]); pin, e1, tp, K1, sK = g('period'), g('eccentricity'), g('t_periastron'), g('semi_amplitude_primary'), g('semi_amplitude_primary_error'); o = Search(S, pin); j, b = o.search(o.r); p = o.refine(j[0]); gain, x, C, a = o.at(p); red = ((o.r**2).sum()-gain)/(o.dof-7)
    sa = np.sqrt(slope(a0, x)@C@slope(a0, x)*red); m = body(a0(x), h['plx'], p[0], h['Mb'])*MJ
    rng = np.random.default_rng(5); t = S['t']*365.25; v = np.r_[0, np.cumsum(np.diff(t) > 1.)]; V = [np.flatnonzero(v == k) for k in range(v[-1]+1)]; clean = o.r-a@x; best = []
    for _ in range(10): R = np.array([clean[np.concatenate([V[k] for k in rng.permutation(len(V))])] for _ in range(2000)]); R = R-(R@o.Q)@o.Q.T; b = o.search(R)[1]; best.append((b/(((R**2).sum(1)-b)/(o.dof-7))).max())
    # inner orbit of the light against the size the velocities demand
    W = 1/S['e']; A = np.c_[base(S), cols(S, pin/365.25, e1 if e1 > .1 else 0., (tp/pin) % 1 if e1 > .1 else 0.), cols(S, *p)]; k = np.ones(len(W), bool)
    for _ in range(3):
        B = A[k]*W[k, None]; n = np.linalg.norm(B, axis=0); Ci = np.linalg.pinv((B/n).T@(B/n), rcond=1e-10); c = Ci@((B/n).T@(S['w'][k]*W[k]))/n; r = (S['w']-A@c)*W; k = abs(r) < 4*max(1.4826*np.median(abs(r[k])), 1)
    Ci = Ci*max(1, (r[k]@r[k])/(k.sum()-A.shape[1]-3))/np.outer(n, n); y = c[5:9]; fs = lambda q: a0(q)*np.sin(np.radians(incl(q))); G = slope(fs, y); asi = K1*pin*86400*np.sqrt(1-e1*e1)/(2*np.pi)/1.495979e8*h['plx']; Rm = fs(y)/asi; sR = Rm*np.hypot(np.sqrt(G@Ci[5:9, 5:9]@G)/fs(y), sK/K1)
    ff = 1.0361e-7*(1-e1*e1)**1.5*K1**3*pin/np.sin(np.radians(incl(y)))**3; m2 = brentq(lambda z: z**3/(h['M1']+z)**2-ff, 1e-3, 5); l1, l2 = light(h['M1']), light(m2); Mb = h['M1']+m2; m3 = np.linspace(.08, 1.8*Mb, 6000); dd = (m3/(Mb+m3)-light(m3)/(l1+l2+light(m3)))*(p[0]**2*(Mb+m3))**(1/3)-a0(x)/h['plx']; m3 = float(m3[np.flatnonzero((dd[:-1] > 0) & (dd[1:] <= 0))[0]])
    out[s] = dict(P=p[0]*365.25, e=p[1], a=float(a0(x)), sa=float(sa), i=float(incl(x)), m=float(m), gain=gain/red, shuffle_max=float(max(best)), R=float(Rm), sR=float(sR), R_dark=float((l1-l2*h['M1']/m2)/(l1+l2)), R_star=float((l1-l2*h['M1']/m2)/(l1+l2+light(m3))), M3_star=m3, N=len(S['t']))
    print(s, {k: round(v, 3) for k, v in out[s].items()}, flush=True)
save('first_program.json', out); print('RESULT first_program')
