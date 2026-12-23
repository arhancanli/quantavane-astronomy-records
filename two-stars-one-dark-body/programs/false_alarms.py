"""False alarms: shuffled residuals, quiet bright stars near by, and the same system put on their data. usage: python false_alarms.py STAR   (about two minutes)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import *
s = sys.argv[1]; rng = np.random.default_rng(3); F = result('fit_%s.json' % s)['best']; p = F['p']; d = positions(s); out = {}
def grid(d, B):
    Q = np.linalg.qr(B/d['s'][:, None])[0]; U, lab = [], []
    for P in np.geomspace(200, 6000, 45):
        for e in (0, .3, .6):
            for ph in (np.arange(6)/6. if e else (0,)): D = orb(d, P, e, (ph-.5)*P)/d['s'][:, None]; D = D-Q@(Q.T@D); u, sv, _ = np.linalg.svd(D, full_matrices=False); u[:, sv < 1e-6*sv[0]] = 0; U.append(u.T); lab.append((P, e, ph))
    return Q, np.concatenate(U), lab
def gains(Q, U, Y): Y = Y-Q@(Q.T@Y); g = ((U@Y)**2).reshape(-1, 4, Y.shape[1]).sum(1); return g.max(0), g.argmax(0), (Y**2).sum(0)
for deg in (1, 3):
    B = np.c_[base(d, deg), orb(d, *p[:3])]; Q, U, lab = grid(d, B); y = d['w']/d['s']; g, j, c = gains(Q, U, y[:, None]); h = np.linalg.qr(np.c_[B, orb(d, *p[3:6])]/d['s'][:, None])[0]; res = (y-h@(h.T@y))*np.sqrt(len(y)/max(1, len(y)-h.shape[1])); raw = y-Q@(Q.T@y); o = dict(gain=g[0], period=lab[j[0]][0], chi2_before=c[0])
    for nm, rr in (('clean', res), ('with_signal', raw)): gg = gains(Q, U, np.array([rr[rng.permutation(len(rr))] for _ in range(2000)]).T)[0]; o['shuffled_'+nm] = gg.max()
    out['degree%d' % deg] = o; print(s, 'path of degree', deg, {k: round(float(v), 1) for k, v in o.items()}, flush=True)
T = {}
for r in rows('quiet_star_positions.csv'):
    if r['near_star'] == s: T.setdefault(r['source_id'], []).append([float(r[k]) for k in ('time_days', 'scan_angle_rad', 'parallax_factor', 'position_mas', 'position_error_mas')])
gn, rec = [], []; b = F
for i, q in T.items():
    a = np.array(q).T; q = dict(zip(('t', 'psi', 'f', 'w', 's'), a))
    if len(q['t']) < 40: continue
    Q, U, lab = grid(q, np.c_[base(q), orb(q, *p[:3])]); y = q['w']/q['s']; g, j, c = gains(Q, U, y[:, None]); gn.append(g[0]); w = q['w']+orb(q, *p[:3])@thiele(b['a1'], b['i1'], b['wA'], b['Om1'])+orb(q, *p[3:6])@thiele(b['a2'], b['i2'], b['w2'], b['Om2']); S = np.hypot(q['s'], np.sqrt(max(0, c[0]/(len(y)-9)-1))*np.median(q['s']))
    D = lambda z: np.c_[base(q), orb(q, p[0], np.clip(z[0], 0, .8), z[1]), orb(q, np.clip(z[2], 200, 3e4), np.clip(z[3], 0, .9), z[4])]; z = least_squares(lambda z: (w-D(z)@wls(D(z), w, S)[0])/S, [p[1], p[2], p[3]*1.05, p[4], p[5]], x_scale=[.05, .5, 30, .05, 30], max_nfev=60).x; a = wls(D(z), w, S)[0]; P2 = np.clip(z[2], 200, 3e4); rec.append((P2, dark(campbell(a[9:13])[0], P2, b['plx'], b['Mb'])*MJ))
rec = np.array(rec); out['quiet'] = dict(stars=len(gn), gains=sorted(gn)); out['put_in'] = dict(period=np.percentile(rec[:, 0], [16, 50, 84]).tolist(), mass=np.percentile(rec[:, 1], [16, 50, 84]).tolist()); print('  %d quiet stars, gains' % len(gn), np.round(sorted(gn)).tolist(), 'put in and found again: period %s mass %s' % (np.round(out['put_in']['period']), np.round(out['put_in']['mass'], 1))); save('false_alarms_%s.json' % s, out); print('RESULT false_alarms', s)
