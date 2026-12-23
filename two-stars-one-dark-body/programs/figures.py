"""The three figures of the paper. usage: python figures.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 6.6, 'axes.linewidth': .6, 'xtick.direction': 'in', 'ytick.direction': 'in', 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
COL = {S1: '#1f5fa8', S2: '#c8501e'}; TEX = os.path.join(HERE, '..', 'tex', ''); NAME = {S1: 'Gaia DR4 1990304238868416256', S2: 'Gaia DR4 743703484570197760'}
f, ax = plt.subplots(2, 3, figsize=(7.1, 4.25), gridspec_kw=dict(width_ratios=(1, 1.15, 1.15)))
for n, s in enumerate((S1, S2)):
    F = result('fit_%s.json' % s); b = F['best']; p = b['p']; d, r = positions(s), velocities(s); D = np.c_[base(d), orb(d, *p[:3]), orb(d, *p[3:6])]; q, _ = wls(D, d['w'], d['s']); res = d['w']-D@q; A, B, Fz, G = q[9:]; c = COL[s]
    a = ax[n, 0]; P, e, Tp = p[3:6]; tt = np.linspace(Tp, Tp+P, 400); X, Y = XY(tt, P, e, Tp); a.plot(B*X+G*Y, A*X+Fz*Y, color='.55', lw=1); X, Y = XY(d['t'], P, e, Tp); xo, yo = B*X+G*Y, A*X+Fz*Y; g = np.sort(d['t']); K = 12 if n == 0 else 9; ph = ((d['t']-Tp)/P % 1 if n == 0 else (d['t']-g[0])/(g[-1]-g[0]+1)); bn = (ph*K).astype(int)
    for k in range(K):
        j = bn == k
        if j.sum() < 4: continue
        M = np.array([np.sin(d['psi'][j]), np.cos(d['psi'][j])]).T/d['s'][j, None]; Ci = np.linalg.pinv(M.T@M); z = Ci@(M.T@(res[j]/d['s'][j])); er = np.sqrt(np.diag(Ci))
        if er.max() < .2: a.errorbar(xo[j].mean()+z[0], yo[j].mean()+z[1], xerr=er[0], yerr=er[1], fmt='o', ms=3, lw=.8, color=c)
    a.plot(0, 0, '+', color='k', ms=6, mew=.8); a.set_aspect('equal', 'datalim'); a.invert_xaxis(); a.set_xlabel('east (mas)'); a.set_ylabel('north (mas)'); a.set_title(s, loc='left', fontsize=7.5, color=c)
    a = ax[n, 1]; cc, hh = rvb(r['t'], *p[:3]); k, xv = wls(np.array([np.ones_like(cc), cc, hh]).T, r['v'], r['e']); z = np.linspace(-.05, 1.05, 400); C_, H_ = rvb(p[2]+z*p[0], *p[:3]); a.plot(z, k[0]+k[1]*C_+k[2]*H_, color='.55', lw=1); a.errorbar((r['t']-p[2])/p[0] % 1, r['v'], r['e'], fmt='o', ms=2.6, lw=.7, color=c); a.set_xlim(-.05, 1.05); a.set_xlabel('phase of the pair (%.2f days)' % p[0]); a.set_ylabel('velocity (km s$^{-1}$)'); a.set_title('velocities of the brighter star', loc='left')
    a = ax[n, 2]; q = np.array(F['profile']); a.plot(q[:, 0], q[:, 1], '-o', ms=2.2, lw=.9, color=c); a.axhline(9, color='.4', ls=':', lw=.8); a.set_yscale('symlog', linthresh=10); a.set_ylim(-1, 3000); a.set_yticks([0, 5, 10, 100, 1000]); a.set_yticklabels(['0', '5', '10', '100', '1000']); a.set_xlabel('outer period (days)'); a.set_ylabel(r'worse than the best fit ($\Delta\chi^2$)'); a.set_title('which outer period?', loc='left')
    if n: a.set_xscale('log'); a.set_xticks([1000, 2000, 5000, 10000, 40000]); a.set_xticklabels(['1000', '2000', '5000', '10000', '40000']); a.minorticks_off()
plt.tight_layout(pad=.5, w_pad=1.1); plt.savefig(TEX+'fig_orbits.pdf'); plt.close()
f, ax = plt.subplots(1, 3, figsize=(7.1, 2.55), gridspec_kw=dict(width_ratios=(1.2, 1, 1)))
a = ax[0]; BR = result('dark_brightness.json')
for s in (S1, S2):
    D = result('dark_spectra_%s.json' % s); b = result('fit_%s.json' % s)['best']; m = np.array(D['curve_m']); a.plot(m[m >= .08], np.array(D['curve_star'])[m >= .08], color=COL[s], lw=1.1); a.plot(m[m <= .08], np.array(D['curve_dark'])[m <= .08], color=COL[s], lw=1.1); a.axhline(b['a2'], color=COL[s], lw=.7, ls='--')
a.set_xscale('log'); a.set_yscale('log'); a.set_ylim(.02, 12); a.set_xlim(.005, 1); a.axvspan(.0124, .0764, color='.9', zorder=0); a.text(.031, .026, 'brown\ndwarfs', ha='center', fontsize=6); a.text(.13, 6.2, 'shining stars', fontsize=6); a.text(.2, .05, 'stars that\ncancel their\nown wobble', fontsize=6, ha='center'); a.annotate('', (.68, .09), (.33, .09), arrowprops=dict(arrowstyle='->', lw=.6)); a.set_xlabel('mass of the third body (suns)'); a.set_ylabel('wobble of the light (mas)'); a.set_title('(a) what could make the wobble', loc='left')
a = ax[1]
for n, s in enumerate((S1, S2)):
    D = result('dark_spectra_%s.json' % s); x = 1.95*n; a.plot(x, D['dark_v'], 's', color=COL[s], ms=6); a.plot([x+.55]*4, [c['chi_v'] for c in D['cases']], 'x', color=COL[s], ms=5); a.plot([x+1.1]*4, [c['chi_v_freed'] for c in D['cases']], '+', color=COL[s], ms=6)
a.set_xticks([0, .55, 1.1, 1.95, 2.5, 3.05]); a.set_xticklabels(['dark\nbody', 'hidden\nstar', 'freed', 'dark\nbody', 'hidden\nstar', 'freed'], fontsize=5.8); a.set_xlim(-.35, 3.4); a.axhspan(12.4, 43.2, color='.9', zorder=0); a.set_ylim(0, 320); a.set_ylabel(r'$\chi^2$ of Gaia velocities'); a.set_title('(b) velocities', loc='left')
a = ax[2]
for n, s in enumerate((S1, S2)):
    B = BR[s]; x = np.array([0, 1, 2, 3])+.16*(2*n-1); y = [B['G_main']]+[B[k][0] for k in ('j_m', 'h_m', 'ks_m')]; e = [np.mean(B['scatter'])]+[B[k][1] for k in ('j_m', 'h_m', 'ks_m')]; a.errorbar(x, y, e, fmt='o', ms=3.4, lw=.8, color=COL[s], label=NAME[s][9:]); a.plot([x[0]-.09]*2, [B['G_low'], B['G_high']], color=COL[s], lw=2.6, alpha=.35)
lo = min(c['mag'] for s in (S1, S2) for c in result('dark_spectra_%s.json' % s)['cases']); hi = max(c['mag'] for s in (S1, S2) for c in result('dark_spectra_%s.json' % s)['cases']); a.axhspan(lo, hi, xmax=.25, color='#d9c27a', alpha=.7, lw=0); a.text(.62, (lo+hi)/2, 'a hidden star\nwould add this in $G$', fontsize=5.8, va='center', ha='left'); a.axhline(0, color='.4', lw=.6, ls=':'); a.set_xlim(-.5, 3.5); a.set_xticks(range(4)); a.set_xticklabels(['$G$', '$J$', '$H$', '$K_s$']); a.set_ylim(-.15, .85); a.set_ylabel('brighter than one star (mag)'); a.set_title('(c) brightness', loc='left'); a.legend(loc='lower right', frameon=False, fontsize=5.4, handletextpad=.1, borderpad=.1)
plt.tight_layout(pad=.5, w_pad=.9); plt.savefig(TEX+'fig_dark.pdf'); plt.close()
f, a = plt.subplots(figsize=(4.5, 3.0)); K = rows('known_objects.csv'); mk = dict(published=('o', 'k', 'published'), gaia=('D', 'k', 'Gaia-14 b (Gaia team)'), deposit=('o', 'none', 'candidates in deposits of December 2026')); seen = set(); FAR = {'hd202206': (1000, 55), 'gaia14': (1700, 62)}; OFF = {'bebop3': (-5, -2), 'kepler1647': (4, -8), 'gaia14': (-5, 3), 'hd202206': (-6, -3), 'bebop4': (6, 2), 'tic229872092': (-6, -5), 'kic9028474': (6, -3), 'hd97841': (-6, -4), 'tic401771671': (-6, -2)}
a.axhspan(13, 80, color='.92', zorder=0); a.text(125, 60, 'brown dwarfs', fontsize=6.5, va='center')
for r in K:
    t = mk[r['status']]; x, y = float(r['outer_period_days']), float(r['mass_jupiter']); a.plot(x, y, t[0], mfc=t[1], mec='k', ms=4, mew=.7, label=t[2] if r['status'] not in seen else None); seen.add(r['status'])
    if r['key'] in FAR: a.annotate(r['short_name'], (x, y), xytext=FAR[r['key']], fontsize=5.4, ha='center', arrowprops=dict(arrowstyle='-', lw=.4, color='.3', shrinkB=2)); continue
    o = OFF.get(r['key'], (5, -2)); a.annotate(r['short_name'], (x, y), xytext=o, textcoords='offset points', fontsize=5.4, ha='right' if o[0] < 0 else 'left')
    if r['key'] == 'bebop4': a.annotate('', (x, y*1.32), (x, y), arrowprops=dict(arrowstyle='->', lw=.6))
b = result('fit_%s.json' % S1); a.errorbar(b['best']['P2'], b['best']['m3'], yerr=[[b['best']['m3']-b['chain']['m3'][0]], [b['chain']['m3'][4]-b['best']['m3']]], fmt='*', ms=9, color=COL[S1], label='1990304238868416256'); b = result('fit_%s.json' % S2); lo, hi = b['chain']['m3'][0], b['chain']['m3'][4]; a.errorbar(1840, 11.7, yerr=[[11.7-lo], [hi-11.7]], fmt='*', ms=9, color=COL[S2], label='743703484570197760'); a.annotate('', (6500, 14.5), (1980, 11.9), arrowprops=dict(arrowstyle='->', lw=.9, color=COL[S2]))
a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(75, 9000); a.set_ylim(.15, 90); a.set_xticks([100, 300, 1000, 3000]); a.set_xticklabels(['100', '300', '1000', '3000']); a.set_yticks([.3, 1, 3, 10, 30]); a.set_yticklabels(['0.3', '1', '3', '10', '30']); a.set_xlabel('period around the pair (days)'); a.set_ylabel('mass (Jupiter masses)'); a.legend(loc='lower right', frameon=False, fontsize=5.6); plt.tight_layout(pad=.4); plt.savefig(TEX+'fig_known.pdf'); print('RESULT figures')
