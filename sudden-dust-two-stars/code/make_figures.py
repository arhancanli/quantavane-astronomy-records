"""Figures of the paper from the files in ../data. python3 make_figures.py"""
import csv, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, '..', 'data', ''); P = os.path.join(H, '..', 'paper', ''); R = lambda n: list(csv.DictReader(open(D + n))); f = lambda x: float(x) if x != '' else np.nan
plt.rcParams.update({'font.size': 8.5, 'font.family': 'serif', 'axes.linewidth': .7, 'pdf.fonttype': 42}); NAME = dict(J085453='Gaia DR4 5524663853586024832', J195819='TYC 3137-2851-1'); IR = R('infrared_halfyear.csv'); GA = R('gaia_visible.csv'); AS = R('asassn_halfyear.csv'); DU = R('dust_by_visit.csv')
fig, ax = plt.subplots(3, 2, figsize=(7.3, 5.7), sharex=True, gridspec_kw=dict(hspace=.07, wspace=.2))
for j, s in enumerate(('J085453', 'J195819')):
    lim = dict(J085453=2018.4, J195819=2017.6)[s]
    for i, (b, lam) in enumerate((('W2', '4.6'), ('W1', '3.4'))):
        for pr, mk in (('first', dict(marker='o', mfc='none', ms=5.5, mew=.8, color='#888888')), ('second', dict(marker='.', ms=6, color='#b2182b' if b == 'W2' else '#e08214'))):
            q = [r for r in IR if r['star'] == s and r['program'] == pr and r[b + '_mag'] != '' and f(r['year']) > 2013]; t = np.array([f(r['year']) for r in q]); m = np.array([f(r[b + '_mag']) for r in q]); e = np.array([f(r[b + '_err']) for r in q]); m0 = np.median(m[t < lim]); y = 100 * (10**(-.4 * (m - m0)) - 1); ax[i, j].errorbar(t, y, 100 * .921 * e * 10**(-.4 * (m - m0)), ls='none', lw=.8, label=pr + ' program', **mk)
        ax[i, j].axhline(0, color='k', lw=.5, ls=':'); ax[i, j].set_ylabel(r'%s $\mu$m, change (%%)' % lam)
    ax[0, j].set_title(NAME[s], fontsize=9.5); g = [r for r in GA if r['star'] == s]; a = ax[2, j]; a.errorbar([f(r['year']) for r in g], [f(r['G_change_pct']) for r in g], [f(r['G_err']) for r in g], fmt='.', ms=3.5, color='k', lw=.6, label='Gaia G'); a.axhline(0, color='k', lw=.5, ls=':'); a.set_ylabel('visible, change (%)')
    if s == 'J195819': z = [r for r in AS if r['star'] == s and r['band'] == 'V and g tied']; e = .9; a.errorbar([f(r['year']) for r in z], [f(r['change_pct']) for r in z], e, fmt='s', ms=3.5, mfc='#92c5de', color='#2166ac', lw=.7, label='ASAS-SN V, g (half-years)'); a.set_ylim(-1.8, 6.4)
    else:
        z = [r for r in AS if r['star'] == s]; v = [r for r in z if r['band'] == 'V']; k = [r for r in z if r['band'] == 'g']; a.errorbar([f(r['year']) for r in v], [f(r['change_pct']) for r in v], 1.6, fmt='^', ms=3.5, mfc='#a6dba0', color='#1b7837', lw=.7, label='ASAS-SN V'); a.errorbar([f(r['year']) for r in k], [f(r['change_pct']) for r in k], 1.6, fmt='s', ms=3.5, mfc='#92c5de', color='#2166ac', lw=.7, label='ASAS-SN g (own zero)'); a.set_ylim(-4, 14)
    a.legend(fontsize=6.8, loc='upper left' if s == 'J085453' else 'upper right', frameon=False, handletextpad=.3); a.set_xlabel('year'); a.set_xlim(2014, 2027.3)
ax[0, 0].legend(fontsize=6.8, frameon=False, loc='upper right'); fig.savefig(P + 'fig_curves.pdf', bbox_inches='tight')
# visible light against dust light
fig, a = plt.subplots(figsize=(3.9, 3.0)); x = np.array([0, 4.])
a.plot(x, 1.8 * x, color='#999999', lw=.8, ls='--'); a.text(1.28, 2.75, 'fixed ratio 1.8', fontsize=6.8, color='#666666', rotation=43)
for s, c, mk in (('J085453', '#1b7837', 'o'), ('J195819', '#762a83', 's')):
    q = [r for r in DU if r['star'] == s and r['gaia_visible_rise_pct'] != '']; X = [f(r['dust_over_star_pct']) for r in q]; Y = [f(r['gaia_visible_rise_pct']) for r in q]; T = [r['year'] for r in q]
    a.plot(X, Y, '-', marker=mk, color=c, ms=4.5, lw=.8, label=NAME[s])
    for u, v, t in zip(X, Y, T): a.annotate('%.1f' % float(t), (u, v), xytext={'2018.79': (-21, -3), '2019.34': (-17, 5), '2019.79': (5, -3), '2017.8': (5, -7), '2018.34': (5, 0)}.get(t, (5, -8)), textcoords='offset points', fontsize=6.5, color=c)
    if s == 'J195819':
        z = [r for r in AS if r['star'] == s and r['band'] == 'V and g tied' and float(r['year']) > 2020.2]; d = [r for r in DU if r['star'] == s and r['gaia_visible_rise_pct'] == '']; U = []
        for y0 in (2020, 2021, 2022, 2023): U.append((np.mean([f(r['dust_over_star_pct']) for r in d if y0 < f(r['year']) < y0 + 1]), np.mean([f(r['change_pct']) for r in z if y0 < f(r['year']) < y0 + 1.0]), y0))
        a.errorbar([u[0] for u in U], [u[1] for u in U], .9, fmt='s', ms=4, mfc='none', color=c, lw=.7); [a.annotate(str(u[2]), (u[0], u[1]), xytext={2020: (5, -1), 2021: (5, -2), 2022: (-19, 6), 2023: (-19, -9)}[u[2]], textcoords='offset points', fontsize=6.5, color=c) for u in U]
a.set_xlabel('light of the dust (% of the star)'); a.set_ylabel('extra visible light (%)'); a.set_xlim(0, 3.5); a.set_ylim(-.5, 6.6); a.legend(fontsize=6.5, frameon=False, loc=(.30, .02)); fig.savefig(P + 'fig_loop.pdf', bbox_inches='tight')
# pictures
pic = R('pictures_W2.csv'); nb = R('neighbours.csv'); fig, ax = plt.subplots(1, 4, figsize=(7.3, 2.05), gridspec_kw=dict(wspace=.08))
for j, s in enumerate(('J085453', 'J195819')):
    for i, k in enumerate(('before', 'new light')):
        z = [r for r in pic if r['star'] == s and r['picture'] == k]; I = np.zeros((17, 17)); cx, cy = float(z[0]['star_x']), float(z[0]['star_y'])
        for r in z: I[int(r['y']), int(r['x'])] = f(r['value_nmgy'])
        a = ax[2 * j + i]; p = 2.75; e = [(cx + .5) * p, (cx - 16.5) * p, (-.5 - cy) * p, (16.5 - cy) * p]; v = np.nanmax(I[5:12, 5:12]); a.imshow(I, origin='lower', extent=e, cmap='gray_r', vmin=-.12 * v, vmax=v); a.plot(0, 0, '+', color='#d73027', ms=11, mew=1.1); q = [(f(r['east_arcsec']), f(r['north_arcsec'])) for r in nb if r['star'] == s]
        if q: a.plot([u[0] for u in q], [u[1] for u in q], 'x', color='#4575b4', ms=4.5, mew=1)
        a.set_title(('5524663853586024832' if s == 'J085453' else NAME[s]) + '\n' + ('before' if i == 0 else 'new light'), fontsize=7.5); a.set_xlim(20, -20); a.set_ylim(-20, 20); a.set_xticks([10, 0, -10]); a.set_yticks([-10, 0, 10]); a.tick_params(labelsize=6.5); a.set_xlabel('east (arcsec)', fontsize=7)
        if 2 * j + i: a.set_yticklabels([])
ax[0].set_ylabel('north (arcsec)', fontsize=7); fig.savefig(P + 'fig_pictures.pdf', bbox_inches='tight')
