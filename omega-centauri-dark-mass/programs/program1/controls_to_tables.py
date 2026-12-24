"""Star list, false centres and artificial clusters as tables (needs the working folder with all runs; kept to show how the tables were made)."""
import numpy as np, csv, re, os
W = os.environ.get('MIDBH', 'WORK') + '/'; T = W + 'release/tables/'
def out(name, head, rows):
    with open(T + name, 'w', newline='') as h: x = csv.writer(h, lineterminator='\n'); x.writerow(head); x.writerows(rows)
    print(name, len(rows))
import sys; sys.path.insert(0, W + 'check2/code'); import midbh_c2_data as dd
o = dd.o; k = np.where(dd.P1 & (dd.r < 10))[0]; k = k[np.argsort(dd.r[k])]; nm = {v[0]: n for n, v in dd.los.items()}; nm[510061] = 'G'
out('stars.csv', ['oMEGACat_ID', 'name', 'x_east_arcsec', 'y_north_arcsec', 'pm_ra_masyr', 'pm_dec_masyr', 'pm_ra_err', 'pm_dec_err', 'f625w', 'f814w', 'sky_speed_kms'], [(int(o['ID'][i]), nm.get(int(o['ID'][i]), ''), '%.4f' % dd.x[i], '%.4f' % dd.y[i], '%.4f' % o['pmra_corrected'][i], '%.4f' % o['pmdec_corrected'][i], '%.4f' % o['pmra_corrected_err'][i], '%.4f' % o['pmdec_corrected_err'][i], '%.3f' % o['f625w'][i], '%.3f' % o['f814w'][i], '%.2f' % dd.v[i]) for i in k])
vs = 232.99; J = 'JWST, Goold et al. 2026'; Q = 'MUSE, Nitschai et al. 2023'
S = [('A', 286.05, 23.51, J, 'yes'), ('B', 233.10, 3.32, J, 'no'), ('C', 148.29, 5.43, J, 'yes'), ('D', 190.53, 10.49, J, 'yes'), ('E', 238.81, 6.76, J, 'yes, mean of both'), ('E', 261.68, 2.7, Q, 'yes, mean of both'), ('F', 232.48, 4.0, Q, 'yes'), ('H', 279.92, 5.89, J, 'no'), ('I', 214.70, 12.15, J, 'no'), ('J', 197.83, 5.23, J, 'no'), ('K', 319.87, 9.99, J, 'no'), ('L', 177.58, 7.78, J, 'no')]
out('speeds.csv', ['star', 'line_of_sight_kms', 'printed_error', 'minus_cluster_kms', 'source', 'used_in_main_fit'], [(a, '%.2f' % v, e, '%.1f' % (v - (vs if q == J else 232.78)), q, u) for a, v, e, q, u in S])
# false centres
F = []; tc = lambda P, Ms, As: 2 * (P[:, 1:].max(0).reshape(len(Ms), -1)[:, As <= .1].max() - max(P[:, 1:].max(0).reshape(len(Ms), -1)[:, As >= .2].max(), P[:, 0].max()))
for f, net in ((W + 'results/stage1.npz', 'normal'), (W + 'check2/out/lane_stage1_wide.npz', 'wider')):
    z = np.load(f); lam = z['lam']; Ms, As = np.unique(lam[1:, 0]), np.unique(lam[1:, 1])
    for i, n in enumerate(z['names']):
        if n[:4] == 'FAKE' or n == 'REAL_P1': P = z['Pf'][i]; r, j = (n.split('_')[1:] if n[:4] == 'FAKE' else (0, 'true')); F.append((1, net, r, j, '%.1f' % tc(P, Ms, As), '%.1f' % (2 * (P[:, 1:].max() - P[:, 0].max()))))
for l in open(W + 'check2/out/fake.log'):
    m = re.match(r'(?:FAKE (\d+)_(\d+)|(TRUE)) .* none (\S+) Tc (\S+)', l)
    if m: F.append((2, 'free', m[1] or 0, m[2] or 'true', '%.1f' % float(m[5]), '%.1f' % float(m[4])))
out('false_centres.csv', ['program', 'net', 'arcsec_from_true_centre', 'number', 'gain_of_compact_body', 'gain_of_any_dark_body'], F)
# artificial clusters
A = []; truth = dict(point=(30000, 0, 'point'), swarm=(30000, .05 * 1.305, 'core'), radial=(30000, 0, 'point, radial orbits'), tang=(30000, 0, 'point, tangential orbits'), big=(45000, .1 * 1.305, 'core'))
for f, s in ((W + 'results/stage1.npz', None), (W + 'results/stage2_big.npz', 1)):
    z = np.load(f); lam = z['lam']; Ms, As = np.unique(lam[1:, 0]), np.unique(lam[1:, 1])
    for i, n in enumerate(z['names']):
        kd = n.split('_')[1]
        if n[:4] != 'MOCK' or kd not in truth: continue
        P = z['Pf'][i] if s is None else z['Pf'][i, s]; C = P[:, 1:].max(0).reshape(len(Ms), -1); D = 2 * (C.max() - C); pm, pa = D.min(1), D.min(0); M, rh, w = truth[kd]; st = 1.193
        lo, hi, a9 = Ms[pm < 6.63].min(), Ms[pm < 6.63].max(), As[pa < 5.41].max() * 1.305
        A.append((1, 'sky' if s is None else 'sky and speeds', w, M, '%.3f' % rh, '%.0f' % Ms[pm.argmin()], '%.0f' % lo, '%.0f' % hi, '%.4f' % a9, 'yes' if lo <= M * 1.01 and hi >= M * .99 else 'no', 'yes' if a9 >= rh * .995 else 'no', '%.1f' % pa[As >= .1].min(), '%.1f' % pa[0]))
t2 = dict(point=(30000, 0, 'point'), p45=(45000, 0, 'point'), s03=(35000, .03 * 1.305, 'core'), s10=(55000, .1 * 1.305, 'core'), jaffe=(60000, .2, 'cusp, fitted as core'))
for kd, (M, rh, w) in t2.items():
    for l in open(W + 'check2/out/mock_%s.log' % kd):
        m = re.match(r'MOCK \S+ \d+ .* M (\S+) a (\S+) a99 (\S+) Mlo (\S+) Mhi (\S+) big (\S+) point (\S+)', l)
        if m: g = [float(x) for x in m.groups()]; a9 = g[2] * 1.305; A.append((2, 'sky and speeds', w, M, '%.3f' % rh, '%.0f' % g[0], '%.0f' % g[3], '%.0f' % g[4], '%.4f' % a9, 'yes' if g[3] <= M <= g[4] else 'no', 'yes' if a9 >= rh * .995 else 'no', '%.1f' % g[5], '%.1f' % g[6]))
out('artificial_clusters.csv', ['program', 'data', 'dark_body', 'true_mass', 'true_half_mass_radius_pc', 'best_mass', 'mass_lo', 'mass_hi', 'half_mass_radius_99', 'range_holds_mass', 'limit_holds_size', 'cost_of_a_ge_0.1pc', 'cost_of_point'], A)
from collections import defaultdict
c = defaultdict(list)
for a in A: c[(a[0], a[1], a[2], a[3], a[4])].append(a)
for q, v in c.items(): print(q, 'n', len(v), 'mass held', sum(x[9] == 'yes' for x in v), 'size held', sum(x[10] == 'yes' for x in v), 'cost wide max', max(float(x[11]) for x in v), 'min', min(float(x[11]) for x in v))
for q in ((1, 'normal'), (1, 'wider'), (2, 'free')): v = [x for x in F if x[:2] == q]; print(q, len(v), 'compact: false max', max(float(x[4]) for x in v if x[3] != 'true'), 'true', [x[4] for x in v if x[3] == 'true'], 'any: false max', max(float(x[5]) for x in v if x[3] != 'true'), [x[5] for x in v if x[3] == 'true'])
