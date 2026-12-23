"""Second program: positions and velocities fitted together. usage: python second_program_fit.py STAR   (about one minute)
Least squares, models without the outer body, scan-angle terms, profile of the outer period, the outer orbit in the velocities, Markov chain, bootstrap over visits."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import *
s = sys.argv[1]; rng = np.random.default_rng(int(s) % 10**6); M1, SM = HOST[s]; d, r = positions(s), velocities(s); out = {}
XS = [1e-3, .05, .5, 30, .05, 30]; N = len(d['t']); pc = lambda x: [float(v) for v in np.percentile(x, [2.5, 16, 50, 84, 97.5])]
def des(p, dd, rr, deg=1, outer=True):
    Da = np.c_[base(dd, deg), orb(dd, p[0], p[1], p[2])]
    if outer: Da = np.c_[Da, orb(dd, p[3], p[4], p[5])]
    c, h = rvb(rr['t'], p[0], p[1], p[2]); return Da, np.array([np.ones_like(c), c, h]).T
def clip(p): p = np.array(p, float); p[1] = np.clip(p[1], 0, .89); p[4] = np.clip(p[4], 0, .94); p[3] = np.clip(p[3], 100, 1e5); return p
def res(p, dd, rr, both=False):
    p = clip(p); Da, Dr = des(p, dd, rr); q, x = wls(Da, dd['w'], dd['s']); qr, xr = wls(Dr, rr['v'], rr['e']); return (q, qr, x, xr) if both else np.r_[(dd['w']-Da@q)/dd['s'], (rr['v']-Dr@qr)/rr['e']]
L = least_squares(res, START[s], args=(d, r), x_scale=XS); best = L.x; q, qr, xa, xr = res(best, d, r, True); D0 = derive(best, q, qr, M1); out['best'] = dict(D0, chi_pos=xa, chi_rv=xr, N=N, Nrv=len(r['t']), p=best.tolist(), gamma=qr[0])
print(s, 'chi2 positions %.1f (N %d) velocities %.1f (N %d)' % (xa, N, xr, len(r['t'])), {k: round(float(v), 3) for k, v in D0.items()})
for deg in (1, 2, 3, 4):                                    # no outer body, straight or curved path
    def f(p): Da, Dr = des(clip([*p, 1e3, 0, 0]), d, r, deg, False); return np.r_[(d['w']-Da@wls(Da, d['w'], d['s'])[0])/d['s'], (r['v']-Dr@wls(Dr, r['v'], r['e'])[0])/r['e']]
    l = least_squares(f, best[:3], x_scale=XS[:3]); out['deg%d' % deg] = 2*l.cost; out['deg%d_pos' % deg] = float((l.fun[:N]**2).sum()); out['bic%d' % deg] = 2*l.cost-xa-xr+(2*(deg-1)-7)*np.log(N)
print('  without the outer body, path of degree 1..4: chi2', [round(out['deg%d' % k], 1) for k in (1, 2, 3, 4)], 'BIC against the orbit', [round(out['bic%d' % k], 1) for k in (1, 2, 3, 4)])
H = np.array([g(3*d['psi']) for g in (np.sin, np.cos)]).T; out['scan3_gain'] = xa-wls(np.c_[des(best, d, r)[0], H], d['w'], d['s'])[1]; print('  two scan-angle terms on top of both orbits gain %.1f' % out['scan3_gain'])
prof = []
for P in (np.r_[np.geomspace(500, 900, 25)] if s == S1 else np.r_[np.geomspace(1000, 3000, 23), 4000, 6000, 1e4, 2e4, 4e4]):
    bx = None
    for e0 in (.1, .5, .8):
        for ph in (0, .25, .5, .75):
            l = least_squares(lambda p: res([p[0], p[1], p[2], P, p[3], p[4]], d, r), [*best[:3], e0, best[5]+(ph if ph < .5 else ph-1)*min(P, 4000)], x_scale=[1e-3, .05, .5, .1, 50], max_nfev=60)
            if bx is None or l.cost < bx.cost: bx = l
    p = clip([bx.x[0], bx.x[1], bx.x[2], P, bx.x[3], bx.x[4]]); qq, qqr, x1, x2 = res(p, d, r, True); D = derive(p, qq, qqr, M1); prof.append((float(P), x1+x2-xa-xr, D['e2'], D['m3']))
out['profile'] = prof; print('  profile of the outer period:', ' | '.join('%.0f d %+.1f' % x[:2] for x in prof[::3]+prof[-5:]))
c, h = rvb(r['t'], *best[3:6]); w = np.radians(D0['w2']); A = np.c_[des(best, d, r)[1], D0['Kdark']*(np.cos(w)*c-np.sin(w)*h)]/r['e'][:, None]; C = np.linalg.inv(A.T@A); x = C@A.T@(r['v']/r['e'])
out['outer_velocity'] = (x[-1]*D0['Kdark'], np.sqrt(C[-1, -1])*D0['Kdark'], D0['Kdark']); print('  outer velocity %.2f +- %.2f km/s, expected for a dark body %.2f' % out['outer_velocity'])
def lp(p):                                                  # linear numbers integrated out
    if not (0 <= p[1] < .9 and 0 <= p[4] < .95 and 100 < p[3] < 1e5) or abs(p[2]-best[2]) > best[0]/2 or abs(p[5]-best[5]) > p[3]/2+200: return -np.inf
    Da, Dr = des(p, d, r); t = -np.log(p[3])
    for D, y, e, pr in ((Da, d['w'], d['s'], np.r_[[100]*5, np.full(8, 1.)]), (Dr, r['v'], r['e'], [200, 60, 60])):
        A = D/e[:, None]; c = np.linalg.cholesky(A.T@A+np.diag(1/np.array(pr)**2)); u = np.linalg.solve(c, A.T@(y/e)); t += -.5*((y/e)@(y/e)-u@u)-np.log(np.diag(c)).sum()
    return t
W, ns = 36, 2500; X = best+rng.normal(size=(W, 6))*np.array([3e-4, .02, .3, 15, .03, 20]); X[:, 1] = abs(X[:, 1]); X[:, 4] = abs(X[:, 4]); l = np.array([lp(x) for x in X]); ch = []
for k in range(ns):
    for h in (0, 1):
        J = np.arange(1-h, W, 2)
        for i in range(h, W, 2):
            z = (1+rng.random())**2/2; y = X[J[rng.integers(len(J))]]; n = y+z*(X[i]-y); ln = lp(n)
            if np.log(rng.random()) < 5*np.log(z)+ln-l[i]: X[i] = n; l[i] = ln
    if k > ns//3 and k % 10 == 0: ch.append(X.copy())
ch = np.concatenate(ch); D_ = []; keep = []
for p in ch[rng.permutation(len(ch))[:2500]]:
    Da, Dr = des(p, d, r); qs = []
    for D, y, e in ((Da, d['w'], d['s']), (Dr, r['v'], r['e'])): A = D/e[:, None]; C = np.linalg.inv(A.T@A); qs.append(rng.multivariate_normal(C@A.T@(y/e), C))
    try: D_.append(derive(p, *qs, max(.4, rng.normal(M1, SM)))); keep.append([*p, *qs[1], D_[-1]['Kdark'], D_[-1]['w2']])
    except Exception: pass
out['chain'] = {k: pc([x[k] for x in D_]) for k in D_[0]}
with open(RES+'chain_%s.csv' % s, 'w') as f: f.write('period1_days,eccentricity1,periastron1_days,period2_days,eccentricity2,periastron2_days,mean_velocity,velocity_cos,velocity_sin,outer_velocity_expected,outer_argument_deg\n'+'\n'.join(','.join('%.6g' % v if j != 0 else '%.6f' % v for j, v in enumerate(x)) for x in keep)+'\n')
for k in ('P2', 'e2', 'a2', 'i2', 'm3', 'Kdark', 'a1', 'i1', 'K1', 'wA', 'wRV', 'R', 'M2', 'Mb', 'im1', 'im2', 'plx', 'aAU', 'ratio', 'ratio_peri'): print('   ', k, np.round(out['chain'][k], 3).tolist())
vis = np.cumsum(np.r_[0, np.diff(d['t']) > .5]); U = np.unique(vis); B = []                  # bootstrap over visits
for b in range(300):
    c = np.concatenate([np.flatnonzero(vis == u) for u in rng.choice(U, len(U))]); k = rng.integers(0, len(r['t']), len(r['t'])); dd, rr = {a: v[c] for a, v in d.items()}, {a: v[k] for a, v in r.items()}
    try: l = least_squares(res, best, args=(dd, rr), x_scale=XS, max_nfev=80); z = res(clip(l.x), dd, rr, True); B.append(derive(clip(l.x), z[0], z[1], M1))
    except Exception: continue
out['boot'] = {k: pc([x[k] for x in B]) for k in B[0]}; out['visits'] = len(U); print('  bootstrap over %d visits: P' % len(U), np.round(out['boot']['P2'], 0), 'mass', np.round(out['boot']['m3'], 1)); save('fit_%s.json' % s, out); print('RESULT second_program_fit', s)
