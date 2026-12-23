"""Draws the three figures of the paper from the tables. Needs numpy and matplotlib. usage: python make_figures.py [folder]"""
import os, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import recompute as r
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(r.HERE, 'paper_source'); o = r.everything()
plt.rcParams.update({'font.size': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'axes.linewidth': .7}); yr = lambda t: 1858.876 + (np.asarray(t) - 0.) / 365.25 + .0
# 1: four quasars, later data against the published curve
rank = {int(q['n']): int(q['rank_by_hash']) for q in r.table('results/check_program_scores.csv') if q['kind'] == 'candidate'}; pick = [63] + [n for n in sorted(rank, key=rank.get) if n != 63 and int(r.SUMMARY[('candidate', n)]['ztf_bins'])][:3]
f, ax = plt.subplots(4, 1, figsize=(6.9, 6.3), sharex=True); T = np.arange(53400, 61200, 10.)
for a, n in zip(ax, pick):
    c = r.CURVES[n]; P, tm, A = float(c['P_d']), float(c['date_of_maximum_MJD']), float(c['half_amplitude_mag']); B = r.BINS[('candidate', n)]; new = T >= 56860; g, z_ = [np.array([q[:3] for q in B if q[3] == s]) for s in (False, True)]; near = [z_[j, 1] - x[1] for x in g for j in [int(np.argmin(abs(z_[:, 0] - x[0])))] if abs(z_[j, 0] - x[0]) < 15]; g[:, 1] += np.median(near) if len(near) > 2 else 0; m0 = np.median(np.r_[g[:, 1], z_[:, 1]]); g[:, 1] -= m0; z_[:, 1] -= m0
    for fr, x, y in r.DRAWS[n][::5]: ph = 2 * np.pi * fr * (T[new] - tm) - np.arctan2(y, x); a.plot(yr(T[new]), -A * np.cos(ph), color='0.80', lw=.5, zorder=1)
    a.plot(yr(T), -A * np.cos(2 * np.pi * (T - tm) / P), color='crimson', lw=1.3, zorder=3); a.axvspan(yr(float(c['curve_start_MJD'])), yr(float(c['curve_end_MJD'])), color='0.93', zorder=0)
    for b, col, lab in ((g, 'royalblue', 'Gaia'), (z_, 'darkorange', 'ZTF')): a.errorbar(yr(b[:, 0]), b[:, 1], b[:, 2], fmt='o', ms=2.3, lw=.5, color=col, zorder=4, label=lab)
    m = max(2.1 * A, 1.08 * max(abs(np.r_[g[:, 1], z_[:, 1]]))); a.set_ylim(m, -m); a.set_title('%s, published curve: %.0f days' % (c['name'].replace('BZQJ1305-1033', 'PG 1302-102'), P), fontsize=8.5, pad=3); a.set_ylabel('change (mag)')
ax[0].legend(loc='lower left', fontsize=7, ncol=2, frameon=False); ax[-1].set_xlabel('year'); ax[-1].set_xlim(2005, 2026.2); ax[-1].set_xticks(range(2006, 2027, 2)); f.tight_layout(h_pad=.4); f.savefig(OUT + '/fig_curves.pdf'); plt.close(f)
# 2: the answers
L = [('First program', None, None, None, 'k'), ('111 candidates', o['first']['F'], max(o['first']['width'], o['first']['boot']), 'o', 'crimson'), ('ordinary quasars', o['first_ordinary']['F'], max(o['first_ordinary']['width'], o['first_ordinary']['boot']), 'o', '0.35'), ('simulated: flicker only', o['sim_drw'][0], o['sim_drw'][1], 's', '0.6'), ('simulated: all steady clocks', o['response'][0], o['response'][1], 's', 'seagreen'),
     ('Check program', None, None, None, 'k'), ('111 candidates', o['check']['slope'], o['check']['error'], 'o', 'crimson'), ('same, false phases', o['check']['false'], o['check']['false_width'], 'o', 'lightcoral'), ('blind: 40 candidates', o['blind_candidate']['slope'], o['blind_candidate']['error'], 'o', 'crimson'), ('blind: 40 ordinary quasars', o['blind_ordinary']['slope'], o['blind_ordinary']['error'], 'o', '0.35')]
W = o['worlds']; L += [('simulated: ' + t, W[k]['slope'], W[k]['spread'], 's', col) for k, t, col in (('drw', 'flicker only', '0.6'), ('steady', 'all steady clocks', 'seagreen'), ('coh3', 'in step for three cycles', 'seagreen'), ('half', 'half the size', 'seagreen'), ('halfcoh', 'half the size and three cycles', 'seagreen'))]
f, a = plt.subplots(figsize=(6.6, 3.5)); y = 0; yt = []; yl = []
for t, v, e, mk, col in L:
    if v is None: y -= .35; a.text(-.37, y, t, fontweight='bold', va='center', ha='right'); y -= 1; continue
    a.errorbar(v, y, xerr=e, fmt=mk, ms=4.5, color=col, lw=1.2); yt.append(y); yl.append(t); y -= 1
a.axvline(0, color='k', lw=.6); a.axvline(1, color='k', lw=.6, ls=':'); a.set_yticks(yt); a.set_yticklabels(yl); a.set_xlim(-.35, 1.1); a.set_ylim(y + .3, .3); a.set_xlabel('light change in step with the published curve (1 = published size)'); f.tight_layout(); f.savefig(OUT + '/fig_answers.pdf'); plt.close(f)
# 3: loss of phase; flicker that looks regular
f, (a, b) = plt.subplots(1, 2, figsize=(6.9, 2.7)); X = [2009.5, 2017.1, 2022.9, 2025.6]; w = W['steady']; a.axvspan(2014.56, 2020.05, color='royalblue', alpha=.13, lw=0); a.axvspan(2020.05, 2025.8, color='darkorange', alpha=.13, lw=0); a.text(2017.3, .435, 'Gaia (and ZTF)', ha='center'); a.text(2022.9, .435, 'ZTF', ha='center')
a.plot(X, [w['phase_error_' + k] for k in ('middle', '2017', '2022', '2025')], 'o-', color='seagreen', ms=4, label='steady clocks, check program'); a.plot(X[1:], o['draw_error'], 's--', color='0.3', ms=4, label='forecasts of the first program'); a.axhline(1.4826 / 4, color='k', ls=':', lw=.8); a.text(2008.6, .378, 'no knowledge of the phase', fontsize=7.5); a.set_ylim(0, .47); a.set_xlim(2008.4, 2026); a.set_xlabel('year'); a.set_ylabel('error of the phase (cycles)'); a.legend(loc='lower right', fontsize=7, frameon=False)
s = np.array([float(q['share_as_regular']) for q in r.table('results/flicker_as_regular.csv')]); b.hist(100 * s, bins=np.arange(0, 101, 5), color='0.6', ec='w'); b.axvline(100 * np.median(s), color='crimson', lw=1.2); b.text(100 * np.median(s) + 2, b.get_ylim()[1] * .9, 'median', color='crimson'); b.set_xlabel('flicker curves that look as regular (per cent)'); b.set_ylabel('candidates'); f.tight_layout(); f.savefig(OUT + '/fig_phase_flicker.pdf'); plt.close(f)
print('figures written to', OUT, '| quasars of figure 1:', pick)
