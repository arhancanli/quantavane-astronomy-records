"""Both figures from tables/.  Needs numpy and matplotlib.   python3 programs/figures.py"""
import csv, os, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'; rd = lambda n: list(csv.DictReader(open(D + 'tables/' + n))); plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42, 'axes.linewidth': .7})
BL, OR, RD, GR = '#1f3a5f', '#d68910', '#c0392b', '#b9c0c9'; KM = 4.74047 * 5.43; PC = 5430 / 206264.806; CEN = (-.2, .4)
S = rd('stars.csv'); V = {}
for r in rd('speeds.csv'): V.setdefault(r['star'], []).append(float(r['minus_cluster_kms']))
vl = {k: v[0] for k, v in V.items()}; vl['E'] = 25.7                         # weighted mean of the two speeds of E, see paper
fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 4.45)); x = np.array([float(r['x_east_arcsec']) for r in S]); y = np.array([float(r['y_north_arcsec']) for r in S]); m = np.array([float(r['f814w']) for r in S]); k = np.hypot(x, y) < 4.6
a.scatter(x[k], y[k], s=np.clip((24 - m[k]) * 6, 2, 40), c=GR, lw=0)
a.add_patch(Circle(CEN, .030 / PC, color=BL, alpha=.18, lw=0)); a.add_patch(Circle(CEN, .030 / PC, fill=False, color=BL, lw=1.6)); a.plot(*CEN, 'k+', ms=10, mew=1.6)
lab = dict(A=(-.38, -.24, 'left'), C=(-.62, .62, 'left'), D=(1.02, 1.07, 'left'), E=(1.25, -.98, 'center'), F=(2.2, 1.32, 'center'))
for r in S:
    n = r['name']
    if n in lab:
        X, Y, u, w = (float(r[c]) for c in ('x_east_arcsec', 'y_north_arcsec', 'pm_ra_masyr', 'pm_dec_masyr')); q = .0092 * KM; a.scatter(X, Y, s=34, c=RD, zorder=4); a.annotate('', (X + q * u, Y + q * w), (X, Y), arrowprops=dict(arrowstyle='-|>', color=RD, lw=1.6))
        tx, ty, al = lab[n]; a.text(tx, ty, '%s  %d km/s' % (n, round(np.hypot(float(r['sky_speed_kms']), vl[n]))), fontsize=8.5, color='#7b241c', ha=al, va='center', zorder=7, bbox=dict(fc='white', ec='none', alpha=.8, pad=.8))
a.annotate('at least 16,000 suns of dark mass\nlie inside this circle:\n0.03 parsec, 0.1 light years', (CEN[0] + .72, CEN[1] + .87), (3.0, 2.55), fontsize=8.5, color=BL, arrowprops=dict(arrowstyle='-', color=BL), ha='left', va='center', bbox=dict(fc='white', ec='none', alpha=.85), zorder=6)
a.set(xlim=(3.2, -3.2), ylim=(-3.2, 3.2), aspect='equal', xlabel='arcseconds east of the centre', ylabel='arcseconds north of the centre'); a.set_title('The heart of omega Centauri: five stars that move too fast', fontsize=9.5)
g = [r for r in rd('cost_grid.csv') if r['program'] == '2']
def prof(ver):
    d = {}
    for r in g:
        if r['version'] == ver and r['cost_2dlnL']: h = float(r['half_mass_radius_pc']); d[h] = min(d.get(h, 1e9), float(r['cost_2dlnL']))
    q = sorted(d); return np.array(q[1:]), np.array([d[h] for h in q[1:]])
b.plot(*prof('acc'), 'o-', color=BL, ms=4, label='swarm with a flat core'); b.plot(*prof('acc_jaffe'), 's-', color=OR, ms=4, label='swarm with a steep cusp'); b.plot(*prof('noA_jaffe'), 's:', color=OR, ms=2.5, lw=1, label='steep cusp, star A left out')
b.axhline(5.41, color='k', ls='--', lw=.8); b.text(.95, 6.2, 'nominal 99 per cent', fontsize=8, ha='right'); b.set_xscale('log'); b.set(xlim=(.009, 1), ylim=(-6.5, 62), xlabel='radius that holds half of the dark mass (parsec)', ylabel=r'how much worse than one body ($2\,\Delta\ln L$)'); b.set_title('The wider the dark mass, the worse it fits', fontsize=9.5); b.legend(loc='upper left', fontsize=8.5, frameon=False)
for q, t in ((.026, '4'), (.1, '30'), (.2, '100'), (.6, '800')): b.text(q, -4.6, t, fontsize=8, color='#7b241c', ha='center')
b.text(.0095, -4.6, 'life (Myr):', fontsize=8, color='#7b241c')
plt.tight_layout(); plt.savefig(D + 'figures/heart.pdf'); plt.savefig(D + 'figures/heart.png', dpi=110); plt.close()
fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 3.05)); F = rd('false_centres.csv'); bins = np.arange(-20, 42, 2)
for p, net, c, l in (('2', 'free', BL, 'program 2'), ('1', 'wider', OR, 'program 1')):
    v = [float(r['gain_of_compact_body']) for r in F if r['program'] == p and r['net'] == net and r['number'] != 'true']; t = [float(r['gain_of_compact_body']) for r in F if r['program'] == p and r['net'] == net and r['number'] == 'true'][0]
    a.hist(v, bins, color=c, alpha=.55 if p == '2' else 1, histtype='stepfilled' if p == '2' else 'step', lw=1.4, label='41 false centres, ' + l); a.axvline(t, color=c, lw=2.2); a.text(t - .7, 15, 'true centre\n' + l, ha='right', va='top', fontsize=8.5, color=c)
a.set(xlim=(-21, 40), ylim=(0, 24), xlabel=r'gain from a compact dark body ($2\,\Delta\ln L$, motions on the sky only)', ylabel='number of centres'); a.legend(loc='upper left', fontsize=8.5, frameon=False)
L = rd('life_cost.csv')
for ver, ls in (('acc', '-'), ('acc_jaffe', '--')):
    for ms, c, n in (('20', RD, 'black holes of 20 suns'), ('5', OR, 'black holes of 5 suns'), ('1.4', BL, 'neutron stars')):
        q = [(float(r['life_myr']), float(r['smallest_cost_2dlnL'])) for r in L if r['program'] == '2' and r['version'] == ver and r['member_suns'] == ms and r['smallest_cost_2dlnL']]; b.plot(*zip(*q), ls, color=c, lw=1.6, label=n if ver == 'acc' else None)
b.plot([], [], 'k-', lw=1, label='flat core'); b.plot([], [], 'k--', lw=1, label='steep cusp'); b.axhline(5.41, color='k', ls='--', lw=.8); b.text(1.1, 6.6, 'nominal 99 per cent', fontsize=8); b.axvline(12000, color='.4', lw=3); b.text(1.02e4, 17, 'age of the cluster', rotation=90, fontsize=8.5, ha='right', va='center')
b.set_xscale('log'); b.set(xlim=(1, 1.5e4), ylim=(0, 72), xlabel='the swarm can live at least so long (million years)', ylabel=r'how much worse than one body ($2\,\Delta\ln L$)'); b.legend(loc='upper left', fontsize=8.2, frameon=False)
plt.tight_layout(); plt.savefig(D + 'figures/controls_life.pdf'); plt.savefig(D + 'figures/controls_life.png', dpi=110); print('RESULT figures done')
