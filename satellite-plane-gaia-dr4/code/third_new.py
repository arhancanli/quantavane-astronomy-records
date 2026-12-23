"""program 3, step 6: objects announced after the rule: Hercules II and Pegasus VIII (2612.35461), Virgo IV (2612.15439), Ursa Major III (2612.18714 calls it a galaxy)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from third_core import *
import third_core as RC
import third_like as R
rng = np.random.default_rng(3); S = [d for d in load() if d['dr4'] or d['n'] == 'Sagittarius']; A = tab_a1()['Ursa Major III']
mk = lambda n, ra, de, D, eD, v, ev, pm, e, rho=0.: dict(n=n, ra=ra, dec=de, D=D, eD=eD, v=v, ev=ev, pm=np.array(pm), e=np.array(e), rho=rho, grp='faint', dr4=True, novl=False)
N3 = [mk('Hercules II', 254.127, 34.953, 99., 5., -226., 3., (-.385, -.079), (.023, .024)), mk('Pegasus VIII', 341.381, 30.033, 59., 5., -224., 15., (.101, -.638), (.028, .029)), mk('Virgo IV', 221.558, -5.399, 56., 3.9, 161.7, 1.6, (-.29, -1.12), (.0215, .0128)), mk('Ursa Major III', 174.708, 31.078, 10., 1., 88.7, 1.3, A['pm'], A['e'], A['rho'])]
for d in N3:
    P, w, X, V = draws(d, 8000, rng); m = (P * w[:, None]).sum(0); m /= np.linalg.norm(m); q = P @ N0; print('%-15s pole (%.0f,%.0f) angle to +normal %.0f deg, in +cone %.2f, -cone %.2f, chance %.2f' % (d['n'], *lb(m), np.degrees(np.arccos(m @ N0)), w[q >= COS].sum(), w[q <= -COS].sum(), reach(pos(d, np.array([d['D']]))[0])))
G = {d['n']: R.grid(d, rng) for d in S + N3}; Tc = sum(G[n] for n in CLASS); fa = [d['n'] for d in S if d['grp'] == 'faint']; best = [n for n in fa if n not in LMC_RULE + ['DELVE 2']]
for nm, L in (('own best 35', best), ('+ Hercules II, Pegasus VIII', best + ['Hercules II', 'Pegasus VIII']), ('+ Virgo IV too', best + ['Hercules II', 'Pegasus VIII', 'Virgo IV']), ('+ Ursa Major III too', best + [d['n'] for d in N3])):
    T = sum(G[n] for n in L); a = R.summ(T); s = R.shared(T, Tc); print('%-30s n=%d lnB %.2f f %.2f (%.2f-%.2f), width as classical <%.2f, P(faint<classical) %.3f' % (nm, len(L), a[0], a[1], a[3], a[4], s[1], s[2]))
T = sum(G[n] for n in best); a = R.summ(T); w = a[5]; cs = (w.sum((0, 1)) * R.CC).sum(); m = w.sum((1, 2)); print('simulated faint satellites (44.6 percent within 36.87 deg of the axis, both senses, against 20) mean f about 0.31: P(f > 0.31) for the faint = %.2f; share with positive sense %.2f' % (m[R.FF > .31].sum(), cs))
import third_key
def p2(L, D, ns=40000):
    s = np.zeros(ns); o = 0; ps = []
    for d in D:
        if d['n'] not in L: continue
        P, w, X, V = draws(d, 6000, rng); x0 = pos(d, np.array([d['D']]))[0]; u, a, b = frame(x0); k = rng.choice(len(w), 300, p=w); t = np.arctan2(P[k] @ b, P[k] @ a); ph = np.linspace(0, 2 * np.pi, 721)[:-1]; tab = ((np.cos(ph[:, None] + t[None]) * (a @ N0) + np.sin(ph[:, None] + t[None]) * (b @ N0)) >= COS).mean(1); s += tab[rng.integers(0, 720, ns)]; o += w[P @ N0 >= COS].sum(); ps.append(reach(x0))
    h = (rng.random((ns, len(ps))) < np.array(ps)).sum(1); return '%.1f against %.1f, p=%.3f (whole numbers: P(N>=%d)=%.3f, P(N>=%d)=%.3f)' % (o, sum(ps), (s >= o - 1e-6).mean(), int(o), (h >= int(o)).mean(), int(o) + 1, (h >= int(o) + 1).mean())
L37 = best + ['Hercules II', 'Pegasus VIII']; print('35:', p2(best, S + N3)); print('37:', p2(L37, S + N3)); L38 = L37 + ['Virgo IV']; print('38:', p2(L38, S + N3)); print('rule 36:', p2([n for n in fa if n not in LMC_RULE], S + N3)); print('38 without Tucana IV, Grus II:', p2([n for n in L38 if n not in ('Tucana IV', 'Grus II')], S + N3)); print('first run 34:', p2([n for n in fa if n not in LMC_RULE + ['Bootes V', 'Draco III']], S + N3)); print('classical:', p2(CLASS, S + N3))
print('in the cone (35):', [(d['n'], round(float((lambda r: r[1][r[0] @ N0 >= COS].sum())(draws(d, 6000, rng))), 2)) for d in S if d['n'] in best and (lambda r: r[1][r[0] @ N0 >= COS].sum())(draws(d, 2000, rng)) > .2])
