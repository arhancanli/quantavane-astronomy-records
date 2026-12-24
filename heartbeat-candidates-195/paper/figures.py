"""The five figures of the paper, made from the tables of this folder only. Needs numpy and matplotlib. Run: python paper/figures.py"""
import csv, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'; rd = lambda p: list(csv.DictReader(open(R + p, newline=''))); f = float
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'axes.linewidth': .6, 'xtick.major.width': .6, 'ytick.major.width': .6, 'legend.frameon': False})
A = rd('candidates_195.csv'); F = {}
for r in rd('folded_195.csv'): F.setdefault(r['gaia_dr4'], []).append((f(r['phase']), f(r['flux_ppm'] or 'nan'), f(r['scatter_ppm'] or 'nan'), int(r['passages'])))
BL, OR, GR = '#1f4e79', '#c55a11', '#8a8a8a'
def orbit(e, n=4000):
    M = np.linspace(-np.pi, np.pi, n + 1); E = M + e * np.sin(M)
    for _ in range(80): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return M / 2 / np.pi, 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)), 1 - e * np.cos(E)
def tide(r, x, y):
    """tidal curve with period, shape, time and angle of the Gaia orbit held; only its height and tilt (0 to 1) are matched to the folded points"""
    ph, nu, d = orbit(f(r['ecc'])); w = np.radians(f(r['omega_gaia_deg'])); best = None; g = np.isfinite(y)
    for s in np.linspace(0, 1, 41):
        t = d ** -3 * (1 - 3 * s * np.sin(nu + w) ** 2); c = np.interp(x[g], ph, t); X = np.c_[c, np.cos(np.interp(x[g], ph, np.unwrap(nu)) + w), np.ones(g.sum())]; q = np.linalg.lstsq(X, y[g], rcond=None)[0]; e = ((y[g] - X @ q) ** 2).sum()
        if q[0] > 0 and (best is None or e < best[0]): best = (e, q[0] * t + q[1] * np.cos(nu + w) + q[2])
    return ph, best[1]
# 1: twelve curves
P = sorted([r for r in A if r['status'] == 'new' and not r['kadlec_2026'] and r['tide_shown_by_both'] == 'yes' and r['strength'] == 'plain'], key=lambda r: -f(r['pulse_peak_to_peak_ppm']))[:12]
fig, ax = plt.subplots(4, 3, figsize=(7.1, 7.6))
for q, r in zip(ax.flat, P):
    x, y, s, n = np.array(F[r['gaia_dr4']]).T; y = y / 1e3; s = s / 1e3 / np.sqrt(np.maximum(n, 1)); ph, m = tide(r, x, y); up = 1.12 * (np.nanmax(y) - np.nanmin(y)); q.errorbar(x, y, s, fmt='o', ms=2.2, lw=.6, c=BL, zorder=3); q.plot(ph, m + up, '-', lw=1., c=OR); q.axvline(0, lw=.5, ls=':', c=GR); q.set_xlim(-.5, .5); q.set_title(f"TIC {r['tic']}", fontsize=7.5, pad=2); q.text(.02, .03, f"$P$ {f(r['period_d']):.2f} d, $e$ {f(r['ecc']):.2f}, $G$ {f(r['G']):.1f}", transform=q.transAxes, fontsize=6.2); lo, hi = q.get_ylim(); q.set_ylim(lo - .13 * (hi - lo), hi); q.tick_params(labelsize=6.5)
fig.supxlabel('orbital phase (0 = closest approach)', fontsize=8.5); fig.supylabel('change of brightness (parts per thousand)', fontsize=8.5); plt.tight_layout(pad=.5, h_pad=.7); plt.savefig(R + 'paper/fig1_curves.pdf'); plt.close(); print('figure 1:', ' '.join(r['tic'] for r in P))
# 2: angle of the light minus the angle of Gaia
V = [v for v in rd('results/tested_8393.csv') if v['result'] in ('pass', 'pulse, direction does not fit') and f(v['z']) > 2]; b = np.arange(-90, 91, 10); fig, ax = plt.subplots(1, 2, figsize=(7.1, 2.5), sharex=True)
for q, hi, t in ((ax[0], True, r'$\sin^2 i\geq0.25$: angle can be measured'), (ax[1], False, r'$\sin^2 i<0.25$: angle hardly measurable')):
    d = np.array([f(v['omega_light_minus_gaia_deg']) for v in V if (f(v['sin2i_light']) >= .25) == hi]); q.hist(d, b, color=BL if hi else GR, alpha=.85, lw=0); fl = (np.abs(d) > 45).sum() / 9; q.axhline(fl, c=OR, lw=1.2, ls='--'); q.axvspan(-30, 30, color=OR, alpha=.08, lw=0); q.set_title(f'{t} ({len(d)} stars)', fontsize=7.5); q.set_xlabel('angle from the light minus angle from Gaia (deg)'); q.set_xticks(range(-90, 91, 30)); print('figure 2:', hi, len(d), 'within 30', (np.abs(d) <= 30).sum(), 'beyond 45', (np.abs(d) > 45).sum())
ax[0].set_ylabel('stars'); plt.tight_layout(pad=.5, w_pad=2.); plt.savefig(R + 'paper/fig2_angle.pdf'); plt.close()
# 3: strength at the true orbit against false orbits
X = rd('results/third_program_1197.csv'); a = {r['gaia_dr4'] for r in A}; fig, q = plt.subplots(figsize=(4.6, 2.6)); b = np.linspace(0, 4, 41); lg = lambda L: np.log10(np.clip([f(r['D'] or 0) for r in L], 1, 1e4)); N = [r for r in X if r['orbit'] != 'true']; T = [r for r in X if r['orbit'] == 'true' and r['gaia_dr4'] in a]
q.hist(lg(N), b, color=GR, alpha=.8, label=f'{len(N)} false orbits'); q.hist(lg(T), b, color=BL, alpha=.8, label=f'the {len(T)} candidates, own orbit'); q.set_xticks(range(5)); q.set_xticklabels(['1 or less', '10', '100', '1,000', '10,000']); q.set_xlabel('strength of the pulse in the third program, $D$'); q.set_ylabel('curves'); q.legend(fontsize=7.5); plt.tight_layout(pad=.5); plt.savefig(R + 'paper/fig3_false_orbits.pdf'); plt.close()
# 4: tide against light and heat
L = sorted(A, key=lambda r: f(r['tide_minus_heat'])); y = np.array([f(r['tide_minus_heat']) for r in L]); h = np.array([r['heat_fits_as_well_first_program'] == 'yes' for r in L]); x = np.arange(1, len(L) + 1); fig, q = plt.subplots(figsize=(4.6, 2.6)); q.plot(x[~h], y[~h], 'o', ms=2.6, c=BL, label='first program: tide fits better'); q.plot(x[h], y[h], 'o', ms=3, mfc='w', mec=OR, mew=.9, label='first program: light and heat fit as well'); q.set_yscale('symlog', linthresh=10); q.axhspan(-9, 9, color=GR, alpha=.25, lw=0); q.set_xlabel('candidates, in order'); q.set_ylabel('tide minus light and heat\n(third program, $\\Delta\\,2\\ln L$)'); q.legend(fontsize=7, loc='lower right'); plt.tight_layout(pad=.5); plt.savefig(R + 'paper/fig4_tide_heat.pdf'); plt.close(); print('figure 4: above 9', (y > 9).sum(), 'between', (np.abs(y) <= 9).sum(), 'below -9', (y < -9).sum())
# 5: period and eccentricity
fig, q = plt.subplots(figsize=(4.6, 2.9)); G = [r for r in A if r['status'] in ('new', 'known variable')]; O = [r for r in A if r not in G]; Y = [r for r in G if r['tide_shown_by_both'] == 'yes']; Z = [r for r in G if r['tide_shown_by_both'] != 'yes']; xy = lambda L: ([f(r['period_d']) for r in L], [f(r['ecc']) for r in L])
al = [(f(v['period_d']), f(v['ecc'])) for v in rd('results/tested_8393.csv') if v['result'] != 'no data']; q.plot(*zip(*al), '.', ms=1, c='#c9c9c9', rasterized=True, zorder=0, label=f'all {len(al):,} tested'); q.plot(*xy(Y), 'o', ms=3.2, c=BL, label=f'in no list, tide shown by both tests ({len(Y)})'); q.plot(*xy(Z), 'o', ms=3.2, mfc='w', mec=BL, mew=.8, label=f'in no list, nature open ({len(Z)})'); q.plot(*xy(O), '*', ms=7, c=OR, label=f'listed by others ({len(O)})'); q.set_xscale('log'); q.set_xticks([1, 2, 5, 10, 20, 40]); q.set_xticklabels(['1', '2', '5', '10', '20', '40']); q.minorticks_off(); q.set_xlim(1, 41); q.set_ylim(.2, 1); q.set_xlabel('period (days)'); q.set_ylabel('eccentricity'); q.legend(fontsize=6.3, loc='upper left', labelspacing=.3); plt.tight_layout(pad=.5); plt.savefig(R + 'paper/fig5_period_ecc.pdf', dpi=300); plt.close(); print('figure 5:', len(Y), len(Z), len(O)); print('RESULT figures')
