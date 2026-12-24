"""Makes tables/*.csv from results/*.npz. Needs numpy and scipy.   python3 programs/make_tables.py"""
import numpy as np, csv, os, re
from scipy.interpolate import RegularGridInterpolator as RI
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'; R1 = D + 'results/program1/'; R2 = D + 'results/program2/'
G = 4.30091e-3
def trh(M, rh, m):      # median relaxation time in Myr, Maoz 1998 (Binney & Tremaine 1987)
    N = M / m; return .14 * N / np.log(np.maximum(.4 * N, 2.)) * np.sqrt(rh**3 / (G * M)) * .9778
def summary(Ms, rhs, P, shape):
    """P[M, rh] = 2 dlnL below the best model"""
    lm, la = np.log(Ms), np.log(rhs); f = RI((lm, la), np.minimum(P, 999.)); X, Y = np.meshgrid(np.linspace(lm[0], lm[-1], 400), np.linspace(np.log(.005), la[-1], 400), indexing='ij'); Q = f((X, Y)); M, rh = np.exp(X), np.exp(Y)
    enc = (lambda r: M * r / (r + rh)) if shape == 'cusp' else (lambda r: M * r**3 / (r * r + (rh / 1.305)**2)**1.5)
    m, s = Q < 6.63, Q < 5.41; T = {k: 300 * trh(M, rh, k) for k in (.6, 1.4, 5, 20)}; c = lambda k, t: Q[T[k] >= t].min() if (T[k] >= t).any() else np.nan
    o = dict(mass_lo=M[m].min(), mass_hi=M[m].max(), mass_best=Ms[P.min(1).argmin()], rh99=rh[s].max(), rh999=rh[Q < 9.55].max(), cost_rh01=Q[rh >= .1].min(), inside003=enc(.03)[m].min())
    for k in (20, 5, 1.4, .6): o['life_%g' % k] = T[k][s].max()
    for k in (20, 1.4, .6):
        for t in (100, 1000): o['cost_%g_%d' % (k, t)] = c(k, t)
    curve = {k: [(t, c(k, t)) for t in np.geomspace(1, 1e4, 41)] for k in (20, 5, 1.4, .6)}
    return o, curve
rows, grid, lives = [], [], []
def add(prog, name, words, Ms, rhs, P, shape):
    o, cu = summary(Ms, rhs, P, shape); rows.append(dict(program=prog, version=name, words=words, shape=shape, **{k: '%.4g' % v for k, v in o.items()}))
    for i, M in enumerate(Ms):
        for j, r in enumerate(rhs): grid.append((prog, name, shape, '%.5g' % M, '%.5g' % r, '%.2f' % P[i, j] if P[i, j] < 900 else ''))
    for k, v in cu.items(): lives.extend((prog, name, shape, k, '%.4g' % t, '' if np.isnan(x) else '%.2f' % x) for t, x in v)
# program 1: normal net and wider net together
f, w = np.load(R1 + 'stage2.npz'), np.load(R1 + 'stage2_wide.npz'); lam = f['lam']; Ms, As = np.unique(lam[1:, 0]), np.unique(lam[1:, 1])
for s, nm, t in ((0, 'sky', 'motions on the sky only'), (1, 'jwst', 'with the five speeds along the line of sight')):
    P = np.maximum(f['Pf'][0, s], w['Pf'][0, s]); C = P[:, 1:].max(0).reshape(len(Ms), -1); q = 2 * (C.max() - C); add(1, nm, t, Ms, As * 1.305, q, 'core')
# program 2
W = dict(base='all data without the measured bends', pm='motions on the sky only', acc='all data', noC='without star C', noA='without star A', noCv='without the JWST speed of star C (C a binary)', accnoCv='all data, without the JWST speed of star C', eject='A or C may be thrown out of the cluster', cAvdM='centre of Anderson and van der Marel 2010', cGold='centre of Goldsbury et al. 2010', cHB='centre of Henault-Brunet et al. 2026', cH24='centre of Haeberle et al. 2024', base_mono='bound stars thin out smoothly with energy', all10='with the speeds of B, H, J, K and L added', accHB='all data, centre of Henault-Brunet et al. 2026', base_jaffe='all data without the measured bends', acc_jaffe='all data', noA_jaffe='without star A')
for nm, t in W.items():
    z = np.load(R2 + 'fit_%s.npz' % nm); L = z['L']; q = 2 * (L.max() - L.max(0)); cu = 'jaffe' in nm; add(2, nm, t, z['Ms'], z['As'] * (1. if cu else 1.305), q, 'cusp' if cu else 'core')
def out(name, head, data):
    with open(D + 'tables/' + name, 'w', newline='') as h: x = csv.writer(h, lineterminator='\n'); x.writerow(head); x.writerows(data)
out('versions.csv', list(rows[0]), [list(r.values()) for r in rows]); out('cost_grid.csv', ['program', 'version', 'shape', 'mass_suns', 'half_mass_radius_pc', 'cost_2dlnL'], grid); out('life_cost.csv', ['program', 'version', 'shape', 'member_suns', 'life_myr', 'smallest_cost_2dlnL'], lives)
# second version of program 1 with one star left out at a time: cost at five scales, from its log
Z = []; ac = np.array([1e-4, .02, .03, .1, .2])
for m in re.finditer(r'without (\w) M\(point\) (\S+) ;.*?: \[(.*?)\] \d+ s', open(D + 'logs/program1_leave_one_out.log').read()):
    c = [float(x) for x in re.findall(r'np\.float64\(([\d.]+)\)', m[3])]; lim = np.exp(np.interp(5.41, c[1:3], np.log(ac[1:3]))) * 1.305; Z.append((m[1], '%.0f' % float(m[2]), '%.3f' % lim, '%.1f' % min(c[3:]), *c))
out('leave_one_out.csv', ['star_left_out', 'best_mass_point', 'half_mass_radius_99_read_between_0.026_and_0.039', 'cost_013', 'cost_point', 'cost_0.026pc', 'cost_0.039pc', 'cost_0.131pc', 'cost_0.261pc'], Z)
for r in rows: print(r['program'], r['version'].ljust(10), r['shape'], ' '.join('%s=%s' % (k, r[k]) for k in list(r)[4:]))
