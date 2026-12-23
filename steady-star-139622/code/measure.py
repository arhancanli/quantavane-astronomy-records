"""OGLE-BLG-ECL-139622: is the period constant, and where did the published change come from?
Reads data/ogle3.dat, data/ogle4.dat (get_ogle.py), data/gaia_g.csv, data/published_2017.csv. Writes numbers.json, tables/*.csv, figure.pdf.
Needs numpy and matplotlib. Usage: python3 measure.py"""
import os, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); YR = 365.25; N = {}
RATE17, ERR17, P17 = -1.943e-4, 0.28e-4, 2.817436                      # Pietrukowicz et al. 2017, table 1 (period near 2005)
year = lambda t: 2000 + (t - 1544.5) / YR                               # t = HJD - 2450000
edges = np.array([1529.5 + YR * k for k in range(0, 30)])               # seasons are cut in the middle of December

def load(ph):
    a = np.loadtxt(os.path.join(R, 'data', 'ogle%d.dat' % ph)); a = a[np.argsort(a[:, 0])]
    t, m, e = a[:, 0] - 2450000, a[:, 1].copy(), np.hypot(a[:, 2], 0.004); s = np.searchsorted(edges, t); raw = m.copy()
    for k in np.unique(s): m[s == k] -= np.median(m[s == k])            # season medians out
    ok = (m > -0.08) & (e < 6 * np.median(e)); return t[ok], m[ok], e[ok], s[ok], raw[ok]
def basis(p, K):
    a = 2 * np.pi * np.outer(p, np.arange(1, K + 1)); return np.c_[np.ones(len(p)), np.cos(a), np.sin(a)]
def template(p, m, w, K=30):
    X = basis(p, K); D = np.diag(np.r_[0, np.tile(np.arange(1, K + 1) ** 2., 2)]) * w.sum() * 1e-5
    return np.linalg.solve(X.T * w @ X + D, X.T * w @ m)
def wls(X, y, e):
    A = X / e[:, None]; C = np.linalg.inv(A.T @ A); b = C @ (A.T @ (y / e)); return b, C, float((((y - X @ b) / e) ** 2).sum())
def season_times(t, m, e, s, P, T0, K=30, it=3):
    """shift of the light curve of every season against the common template, in days"""
    w = 1 / e ** 2; use = np.ones(len(t), bool); grid = np.arange(-0.03, 0.03001, 0.0005)
    for _ in range(it):
        b = template(((t - T0) / P)[use] % 1, m[use], w[use], K); T = basis(np.arange(8192) / 8192., K) @ b
        r = m - np.interp(((t - T0) / P) % 1, np.arange(8192) / 8192., T, period=1); use = np.abs(r) < 6 * 1.4826 * np.median(np.abs(r))
    out = []
    for k in np.unique(s):
        q = (s == k) & use
        if q.sum() < 40: continue
        c = []
        for d in grid:
            y = np.interp(((t[q] - T0) / P - d) % 1, np.arange(8192) / 8192., T, period=1); z = m[q] - y; z = z - np.average(z, weights=w[q]); c.append((w[q] * z * z).sum())
        c = np.array(c); i = int(np.clip(c.argmin(), 8, len(c) - 9)); red = max(c.min() / (q.sum() - 2), 1); f = np.polyfit(grid[i - 8:i + 9] - grid[i], c[i - 8:i + 9] / red, 2)
        out.append((np.average(t[q], weights=w[q]), (grid[i] - f[1] / 2 / f[0]) * P, P / np.sqrt(f[0]), int(q.sum()), k))
    return np.array(out), b
def scan(t, m, e, P, rel, K=30, n=4001):
    """period of one data set alone: least squares with K waves"""
    w = np.sqrt(1 / e ** 2); fs = np.linspace(1 / P * (1 - rel), 1 / P * (1 + rel), n); c = []
    for f in fs: Q, _ = np.linalg.qr(basis((f * (t - t.mean())) % 1, K) * w[:, None]); c.append(-((Q.T @ (w * m)) ** 2).sum())
    return 1 / fs[int(np.argmin(c))]

d3, d4 = load(3), load(4); t, m, e, s, raw = (np.concatenate(x) for x in zip(d3, d4)); N['n3'], N['n4'] = len(np.loadtxt(R + '/data/ogle3.dat')), len(np.loadtxt(R + '/data/ogle4.dat'))
N['first'], N['last'] = float(year(t.min())), float(year(t.max())); N['mag'] = float(np.median(raw[s > 9]))
# ---- 1. one constant period
P = 2.81743; T0 = 5927.5
for _ in range(4):                                                     # refine period and time of the deeper minimum
    S, b = season_times(t, m, e, s, P, T0); g = basis(np.arange(8192) / 8192., 30) @ b; cyc = np.round((S[:, 0] - T0) / P); B, C, ch = wls(np.c_[np.ones(len(S)), cyc], S[:, 1], np.hypot(S[:, 2], 0.001)); P += B[1]; T0 += B[0] + P * (g.argmax() / 8192.)
S, b = season_times(t, m, e, s, P, T0); cyc = np.round((S[:, 0] - T0) / P); g = basis(np.arange(8192) / 8192., 30) @ b; T0 += P * (((g.argmax() / 8192.) + .5) % 1 - .5)
floor = 0.0                                                            # extra error so that the straight line has chi2 = degrees of freedom
for _ in range(60):
    er = np.hypot(S[:, 2], floor); B, C, ch = wls(np.c_[np.ones(len(S)), cyc], S[:, 1], er)
    if ch <= len(S) - 2: break
    floor += 0.0002
N.update(P=P + B[1], eP=float(np.sqrt(C[1, 1])), T0=T0 + 2450000 + B[0], eT0=float(np.sqrt(C[0, 0])), seasons=len(S), chi1=ch, dof1=len(S) - 2, floor_min=floor * 1440, rms_min=float(np.std(S[:, 1] - B[0] - B[1] * cyc, ddof=2) * 1440))
# centre of the deeper eclipse: the point about which it is symmetric
pe = ((t - N['T0'] + 2450000) / N['P'] + .5) % 1 - .5; q = np.abs(pe) < .09; gd = np.arange(-.03, .0301, .0005); z = []
for d in gd: k = (np.abs(pe[q] - d) / .003).astype(int); w = 1 / e[q] ** 2; n_ = np.bincount(k, w, 60); z.append((w * m[q] ** 2).sum() - (np.bincount(k, w * m[q], 60) ** 2 / np.maximum(n_, 1e-9)).sum())
z = np.array(z); i = int(np.clip(z.argmin(), 8, len(gd) - 9)); f = np.polyfit(gd[i - 8:i + 9] - gd[i], z[i - 8:i + 9] / (z.min() / q.sum()), 2); N['T0'] += (gd[i] - f[1] / 2 / f[0]) * N['P']; N['eT0'] = float(np.hypot(N['eT0'], N['P'] / np.sqrt(f[0]))); N['centre_moved'] = float(gd[i])
jack = [wls(np.c_[np.ones(len(S) - 1), np.delete(cyc, k)], np.delete(S[:, 1], k), np.delete(er, k))[0][1] for k in range(len(S))]; N['eP_jack'] = float(np.sqrt((len(S) - 1) / len(S) * ((np.array(jack) - np.mean(jack)) ** 2).sum()))
B2, C2, ch2 = wls(np.c_[np.ones(len(S)), cyc, cyc ** 2], S[:, 1], er); rate = 2 * B2[2] / P * YR; erate = 2 * np.sqrt(C2[2, 2]) / P * YR   # T = T0 + P E + (1/2) P dP/dt E^2
N.update(rate=rate, erate=erate, chi2=ch2, limit3=abs(rate) + 3 * erate, factor=abs(RATE17) / (abs(rate) + 3 * erate), floor_used=floor)
c17 = 0.5 * RATE17 / YR * P; y17 = S[:, 1] - c17 * cyc ** 2; N['chi17'] = wls(np.c_[np.ones(len(S)), cyc], y17, er)[2]
for nm, d, rel in (('3', d3, 1.2e-4), ('4', d4, 8e-5)):
    S1 = S[(S[:, 4] < 11) if nm == '3' else (S[:, 4] >= 11)]; c1 = np.round((S1[:, 0] - T0) / P); b1, C1, h1 = wls(np.c_[np.ones(len(S1)), c1], S1[:, 1], np.hypot(S1[:, 2], floor)); N['P' + nm], N['eP' + nm], N['yr' + nm] = P + b1[1], float(np.sqrt(C1[1, 1])), float(year(np.average(S1[:, 0], weights=1 / S1[:, 2] ** 2)))
    N['Pfree' + nm] = scan(d[0], d[1], d[2], P, rel, 24, 601)
P = N['P']; T0 = N['T0'] - 2450000
late = year(S[-1, 0]); N['late'] = float(late); N['shift_late_d'] = float(0.5 * abs(RATE17) / YR * (S[-1, 0] - (1544.5 + 5 * YR)) ** 2 / P); N['P17_late'] = P17 + RATE17 * (late - 2005)
np.savetxt(R + '/tables/season_times.csv', np.c_[S[:, 0], year(S[:, 0]), cyc, T0 + P * cyc + (S[:, 1] - B[0] - B[1] * cyc), er, (S[:, 1] - B[0] - B[1] * cyc) * 1440, S[:, 3]], delimiter=',', fmt=['%.2f', '%.2f', '%d', '%.4f', '%.4f', '%.1f', '%d'], header='mean_hjd_minus_2450000,mean_year,cycle,minimum_hjd_minus_2450000,error_d,o_minus_c_min,points', comments='')
# a second way, without a template: the centre of the deeper eclipse in groups of years, from its symmetry alone
pe = ((t - T0) / P + .5) % 1 - .5; yr = year(t); M = []; gd = np.arange(-.008, .0081, .0004)
for lo, hi in ((2001, 2003), (2003, 2006), (2006, 2010), (2010, 2012), (2012, 2014), (2014, 2017), (2017, 2021), (2021, 2025)):
    q = (np.abs(pe) < .09) & (yr > lo) & (yr < hi); w = 1 / e[q] ** 2; z = []
    for d in gd: k = (np.abs(pe[q] - d) / .0045).astype(int); z.append((w * m[q] ** 2).sum() - (np.bincount(k, w * m[q], 40) ** 2 / np.maximum(np.bincount(k, w, 40), 1e-9)).sum())
    z = np.array(z); i = int(np.clip(z.argmin(), 6, len(gd) - 7)); f = np.polyfit(gd[i - 6:i + 7] - gd[i], z[i - 6:i + 7] / (z.min() / q.sum()), 2); M.append((lo, hi, q.sum(), t[q].mean(), (gd[i] - f[1] / 2 / f[0]) * P * 1440, P * 1440 / np.sqrt(f[0])))
M = np.array(M); np.savetxt(R + '/tables/primary_symmetry_times.csv', M, delimiter=',', fmt=['%d', '%d', '%d', '%.1f', '%.1f', '%.1f'], header='year_from,year_to,points_near_primary,mean_hjd_minus_2450000,centre_minus_constant_period_min,error_min', comments='')
rm = M[:, 4]; c1 = (M[:, 3] - T0) / P; em = np.hypot(M[:, 5], max(1e-9, np.sqrt(max(0, rm.var(ddof=2) - np.mean(M[:, 5] ** 2))))); b2, v2, h2 = wls(np.c_[np.ones(8), c1, c1 ** 2], rm / 1440, em / 1440); N.update(mir_max=float(np.abs(rm).max()), mir_rate=float(2 * b2[2] / P * YR), mir_erate=float(2 * np.sqrt(v2[2, 2]) / P * YR))
# ---- 2. shape
ph = ((t - T0) / P + .25) % 1 - .25; bins = np.arange(-.25, .75001, .0025); med = np.array([np.median(m[(ph >= a) & (ph < a + .0025)]) for a in bins[:-1]]); top = np.median(m[(np.abs(ph - .25) < .15)])
N['depth1'] = float(med[np.abs(bins[:-1]) < .006].mean() - top); N['depth2'] = float(med[np.abs(bins[:-1] - .5) < .006].mean() - top); x = bins[:-1][(med - top > N['depth1'] / 2) & (np.abs(bins[:-1]) < .1)]; N['width1_h'] = float((x.max() - x.min() + .0025) * P * 24); N['width1_ph'] = N['width1_h'] / 24 / P
N['scatter'] = float(1.4826 * np.median(np.abs(m - np.interp(ph, bins[:-1] + .00125, med))))
# ---- 3. Gaia
G = np.genfromtxt(R + '/data/gaia_g.csv', delimiter=',', names=True); tg, mg, eg = G['bjd_minus_2450000'], G['g_minus_median'], np.hypot(G['g_error'], .003); N['nG'] = len(tg); N['G1'], N['G2'] = float(year(tg.min())), float(year(tg.max()))
gg = basis(np.arange(8192) / 8192., 30) @ template(((t - T0) / P) % 1, m, 1 / e ** 2)
def gchi(Pg, d): y = np.interp(((tg - tg.mean() - d) / Pg + (tg.mean() - T0) / P) % 1, np.arange(8192) / 8192., gg, period=1); X = np.c_[np.ones(len(tg)), y]; w = 1 / eg; q = np.linalg.lstsq(X * w[:, None], mg * w, rcond=None)[0]; return (((mg - X @ q) * w) ** 2).sum(), q[1]
Ps = P + np.arange(-4e-3, 4.001e-3, 2e-5); ds = np.arange(-.12, .1201, .004); H = np.array([[gchi(a, d)[0] for d in ds] for a in Ps]); i, j = np.unravel_index(H.argmin(), H.shape); red = H.min() / (len(tg) - 4); c = H.min(1) / red; Pf = Ps[i] + np.arange(-1.5e-4, 1.51e-4, 2.5e-6); H2 = np.array([[gchi(a, d)[0] for d in ds[max(j - 6, 0):j + 7]] for a in Pf]); c = H2.min(1) / red; i = int(c.argmin()); lim = Pf[c < c.min() + 4]; Ps = Pf
N.update(PG=float(Ps[i]), PG_lo=float(lim.min()), PG_hi=float(lim.max()), redG=float(red), ampG=float(gchi(Ps[i], ds[j])[1]), dchiG_const=float((gchi(P, 0)[0] - H.min()) / red)); c = H.min(0) / red; f = np.polyfit(ds[j - 5:j + 6] - ds[j], c[j - 5:j + 6], 2); N.update(dG_min=float((ds[j] - f[1] / 2 / f[0]) * 1440), edG_min=float(1440 / np.sqrt(f[0]))); N['yrG'] = float(year(tg.mean()))
N['P17_G'] = P17 + RATE17 * (N['yrG'] - 2005); N['chiG_const'] = float(gchi(P, 0)[0] / red); N['chiG_17'] = float(min(gchi(N['P17_G'], d)[0] for d in np.arange(-1.4, 1.4, .01)) / red); N['PGcat'], N['ePGcat'] = 1 / 0.35494782, 1.0067e-5 / 0.35494782 ** 2
# ---- 4. one period per season, as in 2017, for the real star and for a star of constant period
W = np.loadtxt(R + '/data/published_2017.csv', delimiter=',', skiprows=1); t3, m3, e3, s3, _ = d3; w3 = 1 / (e3 ** 2 + 1e-4); tr = np.interp(((t3 - T0) / P) % 1, np.arange(8192) / 8192., gg, period=1); res = m3 - tr; res -= np.median(res); rng = np.random.default_rng(20261223); Y = [m3, tr]
for _ in range(200):
    q = res.copy()
    for k in np.unique(s3): i = np.where(s3 == k)[0]; q[i] = rng.permutation(res[i])
    Y.append(tr + q)
Y = np.array(Y).T; seas = [k for k in np.unique(s3) if (s3 == k).sum() >= 40]; sy = np.array([t3[s3 == k].mean() for k in seas]); near = np.array([int(np.abs(sy - v).argmin()) for v in W[:, 0]]); N['seasons17'] = [int(year(v)) for v in W[:, 0]]
def slope(p, we=None):
    we = 1 / W[:, 2] ** 2 if we is None else we; x = year(W[:, 0]); x = x - np.average(x, weights=we); return (we * x * (p - np.average(p, weights=we))).sum() / (we * x * x).sum()
N['slope_read'] = float(slope(W[:, 1])); fs = 1 / P * (1 + np.linspace(-1.5e-3, 1.5e-3, 301)); tab = []; keep = {}
for K in range(1, 15):
    PP = np.empty((len(seas), Y.shape[1]))
    for a, k in enumerate(seas):
        q = s3 == k; w = np.sqrt(w3[q]); yy = Y[q] * w[:, None]; x = t3[q] - t3[q].mean(); G2 = np.empty((len(fs), Y.shape[1]))
        for u, f in enumerate(fs): Q, _ = np.linalg.qr(basis((f * x) % 1, K) * w[:, None]); G2[u] = ((Q.T @ yy) ** 2).sum(0)
        i = np.clip(G2.argmax(0), 1, len(fs) - 2); c0 = np.arange(Y.shape[1]); y0, y1, y2 = G2[i - 1, c0], G2[i, c0], G2[i + 1, c0]; PP[a] = 1 / (fs[i] + np.clip(.5 * (y0 - y2) / (y0 - 2 * y1 + y2), -1, 1) * (fs[1] - fs[0]))
    q = PP[near]; sl = np.array([slope(q[:, j]) for j in range(q.shape[1])]); keep[K] = q; tab.append((K, sl[0], sl[1], sl[2:].mean(), sl[2:].std(), int((sl[2:] < RATE17).sum()), np.sqrt(np.mean((q[:, 0] - W[:, 1]) ** 2)), (((q[:, 0] - W[:, 1]) / W[:, 2]) ** 2).sum()))
tab = np.array(tab); np.savetxt(R + '/tables/season_periods_by_waves.csv', tab, delimiter=',', fmt=['%d', '%.3e', '%.3e', '%.3e', '%.1e', '%d', '%.2e', '%.2f'], header='waves,slope_real_star_d_per_yr,slope_constant_star_no_noise,slope_constant_star_mean_of_200,scatter_of_200,of_200_steeper_than_published,rms_real_minus_published_d,chi2_real_minus_published_7_points', comments='')
KB = int(tab[tab[:, 7].argmin(), 0]); N.update(KB=KB, KB_rms=float(tab[KB - 1, 6]), KB_chi=float(tab[KB - 1, 7]), KB_real=float(tab[KB - 1, 1]), KB_const=float(tab[KB - 1, 2]), KB_mean=float(tab[KB - 1, 3]), KB_std=float(tab[KB - 1, 4]), KB_n=int(tab[KB - 1, 5]), chi_const_line=float((((W[:, 1] - P) / W[:, 2]) ** 2).sum()))
q = keep[KB]; np.savetxt(R + '/tables/season_periods.csv', np.c_[np.floor(year(W[:, 0])), W[:, 1], W[:, 2], q[:, 0], q[:, 1], q[:, 2:].mean(1), q[:, 2:].std(1)], delimiter=',', fmt=['%d'] + ['%.6f'] * 6, header='season,published_2017_period_d,published_error_d,real_star_same_method_d,constant_star_no_noise_d,constant_star_mean_of_200_d,scatter_of_200_d', comments='')
pe = ((t3 - T0) / P + .5) % 1 - .5; N['ecl_nights'] = {str(int(year(sy[a]))): int(len(np.unique(np.floor(t3[(s3 == k) & (np.abs(pe) < .03)])))) for a, k in enumerate(seas)}; N['season_points'] = {str(int(year(sy[a]))): int((s3 == k).sum()) for a, k in enumerate(seas)}
N['dP34'], N['edP34'], N['dP34_17'] = N['P4'] - N['P3'], float(np.hypot(N['eP3'], N['eP4'])), RATE17 * (N['yr4'] - N['yr3'])
json.dump(N, open(R + '/numbers.json', 'w'), indent=1); print(json.dumps(N)); print(tab)
# ---- 5. figure
fig, ax = plt.subplots(1, 3, figsize=(13, 4.3)); a = ax[0]; pg = ((tg - T0) / P + .25) % 1 - .25; off = np.median(m)
for tt, mm, c, lab, o in ((d3[0], d3[1], 'C0', 'OGLE-III 2001-2009', 0), (d4[0], d4[1], 'C1', 'OGLE-IV 2010-2024', .12), (tg, mg - np.median(mg), 'k', 'Gaia %d-%d' % (N['G1'], N['G2']), .24)): a.plot(((tt - T0) / P + .25) % 1 - .25, mm + o, '.', ms=1.4 if c != 'k' else 5, c=c, label=lab, rasterized=True)
a.set_ylim(.47, -.15); a.legend(loc='upper center', fontsize=7.5, markerscale=3, ncol=2, columnspacing=.6, handletextpad=.1); a.set_xlabel('phase, one constant period of %.6f d' % P); a.set_ylabel('magnitude, shifted'); a.set_title('(a) folded light curves', fontsize=10)
a = ax[1]; a.errorbar(year(S[:, 0]), (S[:, 1] - B[0] - B[1] * cyc) * 24, er * 24, fmt='ko', ms=4, label='season times'); u = np.linspace(2001, 2025, 200); a.plot(u, 24 * .5 * RATE17 * (u - 2005) ** 2 * YR / P, 'r-', label='published change'); a.set_ylim(-14, 3); a.axhline(0, c='grey', lw=.7); a.legend(fontsize=8, loc='lower left'); ii = a.inset_axes([.60, .12, .37, .42]); ii.errorbar(year(S[:, 0]), (S[:, 1] - B[0] - B[1] * cyc) * 1440, er * 1440, fmt='ko', ms=2, lw=.8); ii.axhline(0, c='grey', lw=.7); ii.set_ylim(-9, 9); ii.tick_params(labelsize=6); ii.set_title('minutes', fontsize=7, pad=2); a.set_xlabel('year'); a.set_ylabel('early (-) or late (+), hours'); a.set_title('(b) times of eclipse against a constant period', fontsize=10)
a = ax[2]; yy = year(W[:, 0]); a.errorbar(yy, W[:, 1], W[:, 2], fmt='ro', ms=5, label='published in 2017 (read from their figure)'); a.plot(yy, q[:, 0], 'bs', mfc='none', label='our periods, %d waves, same nights' % KB); a.errorbar(yy + .08, q[:, 2:].mean(1), q[:, 2:].std(1), fmt='g^', mfc='none', label='artificial star of constant period'); a.axhline(P, c='grey', lw=.9); a.ticklabel_format(useOffset=False); a.set_ylim(2.8168, 2.8187); a.legend(fontsize=7.5, loc='upper right'); a.set_xlabel('year'); a.set_ylabel('period from one season (d)'); a.set_title('(c) one period per season', fontsize=10)
plt.tight_layout(); plt.savefig(R + '/figure.pdf', dpi=250); plt.savefig(R + '/figure.png', dpi=110)
