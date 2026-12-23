"""Expected velocities for observers, January 2027 to December 2028. usage: python observing_dates.py   (seconds; needs results of second_program_fit.py)
The outer curve is for a dark body. Its sign is not known: positions alone cannot tell which side of the orbit is nearer to us."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import *
from datetime import datetime, timedelta
D0 = datetime(2017, 7, 2, 9); iso = lambda t: (D0+timedelta(days=float(t))).strftime('%Y-%m-%d'); T1 = (datetime(2027, 1, 1)-D0).total_seconds()/86400; TAB = os.path.join(HERE, '..', 'tables', ''); os.makedirs(TAB, exist_ok=True); out = {}; ex = []
for s in (S1, S2):
    F = result('fit_%s.json' % s)['best']; p = F['p']; C = np.array([[float(v) for v in r.values()] for r in csv.DictReader(open(RES+'chain_%s.csv' % s))]); C = C[np.random.default_rng(1).permutation(len(C))[:400]]; t = np.arange(T1, T1+731, .05 if s == S2 else .1); tt = np.arange(T1, T1+731, 1.)
    outer = lambda P, e, Tp, K, w, t: (lambda c, h: K*(np.cos(np.radians(w))*c-np.sin(np.radians(w))*h))(*rvb(t, P, e, Tp)); inner = lambda q, t: (lambda c, h: q[6]+q[7]*c+q[8]*h)(*rvb(t, q[0], q[1], q[2]))
    best = np.r_[p[:3], p[3:6], F['gamma'], F['K1']*np.cos(np.radians(F['wRV'])), -F['K1']*np.sin(np.radians(F['wRV'])), F['Kdark'], F['w2']]; o = np.array([outer(*q[3:6], q[9], q[10], tt) for q in C]); ob = outer(*p[3:6], F['Kdark'], F['w2'], tt); vb = inner(best, t); P = p[0]
    # extremes of the pair's own swing
    for nm, sg in (('maximum', 1), ('minimum', -1)):
        k = [m for m in range(1, len(t)-1) if sg*vb[m] >= sg*vb[m-1] and sg*vb[m] > sg*vb[m+1]]
        dT = [];  m0 = t[k[0]]; w = np.arange(m0-P/2, m0+P/2, P/600)
        for q in C: x = w[(sg*inner(q, w)).argmax()]; dT.append((x-m0+P/2) % P-P/2)
        for m in k: ex.append([s, 'pair', nm, iso(t[m]), '%.1f' % (2457936.875+t[m]), '%.1f' % np.std(dT), '%.1f' % vb[m]])
        out['%s_%s' % (s, nm)] = [iso(t[m]) for m in k]; out['%s_%s_error' % (s, nm)] = float(np.std(dT))
    if s == S1:
        for nm, sg in (('maximum', 1), ('minimum', -1)): k = int((sg*ob[:600]).argmax()); x = tt[(sg*o[:, :600]).argmax(1)]; out['outer_'+nm] = (iso(tt[k]), float(np.std(x)), float(ob[k])); ex.append([s, 'outer body', nm, iso(tt[k]), '%.1f' % (2457936.875+tt[k]), '%.0f' % np.std(x), '%.2f' % ob[k]])
    lo, hi = np.percentile(o, [16, 84], axis=0); out['span_'+s] = float(ob[:365].max()-ob[:365].min()); out['span_year_'+s] = np.percentile(o[:, :365].max(1)-o[:, :365].min(1), [16, 50, 84]).tolist()
    ti = np.arange(T1, T1+731, 5. if s == S1 else 1.); I = np.array([inner(q, ti) for q in C]); O = np.array([outer(*q[3:6], q[9], q[10], ti) for q in C])
    with open(TAB+'expected_velocities_%s.csv' % s, 'w') as f:
        f.write('date,JD,pair_velocity_km_s,pair_velocity_error,outer_velocity_dark_body_km_s,outer_low_16,outer_high_84\n')
        for i, x in enumerate(ti): f.write('%s,%.2f,%.2f,%.2f,%.3f,%.3f,%.3f\n' % (iso(x), 2457936.875+x, inner(best, np.array([x]))[0], np.std(I[:, i]), outer(*p[3:6], F['Kdark'], F['w2'], np.array([x]))[0], *np.percentile(O[:, i], [16, 84])))
    out['months_'+s] = [(m, float(np.interp((datetime(2027, m, 15)-D0).total_seconds()/86400, tt, ob)), *[float(np.interp((datetime(2027, m, 15)-D0).total_seconds()/86400, tt, z)) for z in (lo, hi)]) for m in range(1, 13)]
with open(TAB+'velocity_extremes.csv', 'w') as f: f.write('star,orbit,extreme,date,JD,date_error_days,velocity_km_s\n'+'\n'.join(','.join(x) for x in ex)+'\n')
save('observing_dates.json', out); print({k: v if not isinstance(v, list) else v[:6] for k, v in out.items()}); print('RESULT observing_dates')
