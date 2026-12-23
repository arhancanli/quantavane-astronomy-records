"""WASP-4 b: transit times to come if the orbit decays, and if a distant companion pulls on the star.

Reads  ../data/wasp4_model_inputs.csv
Writes ../data/wasp4_predictions.csv, ../data/wasp4_difference.csv and ../data/wasp4_numbers.json
Run:   python3 wasp4_predict.py        (numpy and astropy; a few seconds, no internet)

Both models are taken from their papers; nothing is fitted again.
DECAY      Basturk et al. 2025 (arXiv:2506.15022), equation 3 and table 6
COMPANION  Winn & Stefansson 2025 (arXiv:2510.05229), equation 14 and table 1 (best fit): the velocity of the
           star is a cubic in time, and the light travel time is its integral divided by the speed of light
CIRCLE     Harre et al. 2026 (arXiv:2611.16782), table 2, circular orbit.  Added after the rule was fixed, for comparison only.
"""
import csv, json, os
import numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', ''); c = 299792458.; yr = 365.25; DAY = 86400.
I = list(csv.DictReader(open(D + 'wasp4_model_inputs.csv'))); role = lambda r: [(float(a['bjd_tdb']), float(a['error_s'] or 0), a['note']) for a in I if a['role'] == r]
pre, tess, own = role('published'), role('tess_2022_collection'), role('tess_sector_mean'); mid = {a[2].split()[-1]: a[0] for a in role('sector_middle')}
P = 1.33823138; ORG = 2457000.
# ---- decay
decay = lambda E: 2456505.749138 + 1.338231380 * E - .98e-10 * E**2; ED = lambda t: np.round((t - 2456505.749138) / P); sD = np.array([2.9e-5, 1.92e-8, 1.21e-11])
# the paper prints no correlations: they follow from where its data lie (published, four TESS sectors, 11 own transits)
e = np.r_[ED(np.array([a[0] for a in pre])), np.repeat([ED(a[0]) for a in own], 16), np.linspace(1500, 2750, 11).round()]; X = np.c_[np.ones_like(e), e, e**2]
C0 = np.linalg.inv(X.T @ X / 43.**2 * DAY**2); s = np.sqrt(np.diag(C0)); CD = C0 / np.outer(s, s) * np.outer(sD, sD)
v = lambda E: np.array([1, E, E * E], float); errD = lambda E: np.sqrt(v(E) @ CD @ v(E)) * DAY; errDind = lambda E: np.sqrt(((v(E) * sD)**2).sum()) * DAY
# ---- companion, cubic velocity.  The paper does not state the zero of its time; BJD 2457000 fits the published times better than the other choice, the reference transit
BF = ((-17.4, -1.03, .180), 1.33823139, 2456180.558718); MG = ((-17.3, -1.04, .181), 1.338231395, 2456180.558717); kC = lambda t: np.round((t - 2456180.558717) / P)
def comp(k, b, P1, t0, org=ORG):
    a = (t0 - org) / yr; x = (t0 + k * P1 - org) / yr; return t0 + k * P1 + sum(b[j] * (x**(j + 2) - a**(j + 2)) / (j + 2) for j in range(3)) / c * yr
def zero_test(org):
    y = np.array([a[0] for a in pre + tess]); w = 1 / np.maximum([a[1] for a in pre + tess], 25.); g = 1 / w < 60; r = (y - np.array([comp(k, *BF, org) for k in kC(y)])) * DAY; return float((((r * w)[g & (abs(r * w) < 6)])**2).sum()), int(g.sum())
q0 = np.array([MG[1], MG[2], *MG[0]]); H = np.array([1e-7, 1e-4, 1, .1, .02])
def grad(t): k = kC(t); f = lambda q: comp(k, q[2:5], q[0], q[1]) * DAY; return np.array([(f(q0 + np.eye(5)[i] * H[i]) - f(q0 - np.eye(5)[i] * H[i])) / (2 * H[i]) for i in range(5)])
# error matrix of their joint fit, rebuilt from the places of the times and velocities and scaled to the printed errors
g = np.random.default_rng(0); tt = np.r_[[a[0] for a in pre][:66], np.repeat([a[0] for a in own], [18, 14, 15, 16]), np.full(15, 2460920.)]; A = np.zeros((9, 9)); At = np.zeros((5, 5))
for t in tt: u = np.r_[grad(t), 0, 0, 0, 0] / 25.; A += np.outer(u, u); At += np.outer(u[:5], u[:5])
for n, t, z in [('C', t, 22.) for t in np.r_[np.linspace(2454280, 2454440, 14), np.linspace(2455000, 2456500, 9)]] + [('H', t, 13.) for t in np.linspace(2455100, 2456600, 5)] + [('K', t, 6.) for t in np.r_[2455528., np.linspace(2456200, 2458710, 7), 2459189.7]]:
    x = (t - ORG) / yr; u = np.r_[0, 0, x, x * x, x**3, np.sin(g.uniform(0, 6.28)), [n == 'C', n == 'H', n == 'K']] / z; A += np.outer(u, u)
C1 = np.linalg.inv(A)[:5, :5]; s = np.sqrt(np.diag(C1)); printed = np.array([2.35e-8, 3.3e-5, 1.05, .145, .0325]); CC = C1 / np.outer(s, s) * np.outer(printed, printed); errC = lambda t: np.sqrt(grad(t) @ CC @ grad(t)); iRV = np.linalg.inv(C1) - At
# ---- companion on a circle (velocity 75.6 m/s, 8570 d; star farthest from us at BJD 2457710)
circ = lambda n: 2456505.748859 + 1.338231202 * n + 75.6 * 8570 / (2 * np.pi * c) * np.cos(2 * np.pi * (2456505.748859 + 1.338231202 * n - 2457710) / 8570)
def row(t): k = kC(t); tc = comp(k, *BF); E = ED(tc); td = decay(E); n = np.round((tc - 2456505.748859) / P); return dict(epoch=int(E), decay=td, companion=tc, circle=circ(n), d=(tc - td) * DAY, eD=errD(E), eDi=errDind(E), eC=errC(tc))
# ---- when could times alone tell?  Times without noise from one model, best fit of the other, chi2 left over
def left(B):
    t = np.array([x[0] for x in B]); s = np.array([x[1] for x in B]); k = kC(t); y = np.array([comp(a, *BF) - decay(E) for a, E in zip(k, ED(t))]) * DAY; x = (t - ORG) / 3000; X = np.vander(x, 3) / s[:, None]; r = y / s - X @ np.linalg.lstsq(X, y / s, rcond=None)[0]
    G = np.array([grad(a) for a in t]); W = (G / s[:, None]**2).T; q = np.linalg.solve(W @ G + iRV, W @ y); z = (y - G @ q) / s; return float(r @ r), float(z @ z + q @ iRV @ q)
def left_circle(B):
    """times from the circular orbit, best parabola"""
    t = np.array([x[0] for x in B]); s = np.array([x[1] for x in B]); n = np.round((t - 2456505.748859) / P); y = (circ(n) - decay(ED(circ(n)))) * DAY; X = np.vander((t - ORG) / 3000, 3) / s[:, None]; r = y / s - X @ np.linalg.lstsq(X, y / s, rcond=None)[0]; return float(r @ r)
def main():
    N = {}; N['zero_test_2457000'], N['zero_test_n'] = zero_test(ORG); N['zero_test_reference_transit'], _ = zero_test(2456180.558717)
    for s in ('96', '103', '105', '106'): r = row(mid[s]); N['difference_s_sector_' + s] = r['d']; N['err_decay_s_sector_' + s] = r['eD']; N['err_companion_s_sector_' + s] = r['eC']
    N['needed_s_2026'] = 3 * np.hypot(np.hypot(5.8, N['err_decay_s_sector_105']), N['err_companion_s_sector_105'])
    B = [(a[0], 25.) for a in pre][:66] + [(mid[q], np.hypot(z, 3.)) for q, z in zip(('2', '28', '29', '69', '96', '103', '105', '106'), (7.5, 10.2, 8.3, 9.4, 8.5, 8.5, 8.5, 8.5))]; N['chi2_now_companion_true'], N['chi2_now_decay_true'] = left(B); F = {}; Z = {}
    for y in range(2027, 2037): B.append((2451545 + (y + .5 - 2000) * yr, np.hypot(8.5, 3.))); F[y] = left(B); Z[y] = left_circle(B)
    N['forecast_chi2'] = {str(y): [round(q, 1) for q in F[y]] for y in F}; N['forecast_chi2_circular_orbit_true'] = {str(y): round(Z[y], 1) for y in Z}; N['year_3sigma_circular_orbit_true'] = min(y for y in Z if Z[y] >= 9)
    N['year_3sigma_companion_true'] = min(y for y in F if F[y][0] >= 9); N['year_3sigma_decay_true'] = min(y for y in F if F[y][1] >= 9)
    # one transit a year that can be watched from Chile: the one highest in a dark sky at La Silla
    from astropy.time import Time; from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun; import astropy.units as U; from astropy.utils import iers; iers.conf.auto_download = False; iers.conf.iers_degraded_accuracy = 'warn'
    site = EarthLocation(lon=-70.7317 * U.deg, lat=-29.2567 * U.deg, height=2400 * U.m); star = SkyCoord(353.56286 * U.deg, -42.06140 * U.deg); out = []
    for y in range(2027, 2032):
        best = None; t0 = Time('%d-08-15' % y).jd
        for k in range(int(kC(t0)), int(kC(t0 + 75)) + 1):
            tc = comp(k, *BF); T = Time(tc, format='jd', scale='tdb', location=site); T = T - T.light_travel_time(star, kind='barycentric'); f = AltAz(obstime=T, location=site); alt = star.transform_to(f).alt.deg; sun = get_sun(T).transform_to(f).alt.deg
            if sun < -18 and (best is None or alt > best[0]): best = (alt, tc, T.utc.iso[:16])
        r = row(best[1]); out.append(dict(year=y, epoch=r['epoch'], utc_at_la_silla=best[2], altitude_deg='%.0f' % best[0], bjd_tdb_decay='%.5f' % r['decay'], error_decay_s='%.0f' % r['eD'], error_decay_uncorrelated_s='%.0f' % r['eDi'], bjd_tdb_companion='%.5f' % r['companion'], error_companion_s='%.0f' % r['eC'], companion_minus_decay_s='%.0f' % r['d'], difference_over_error='%.1f' % (r['d'] / np.hypot(r['eD'], r['eC'])), bjd_tdb_circular_orbit='%.5f' % r['circle'], circular_minus_decay_s='%.0f' % ((r['circle'] - r['decay']) * DAY)))
    w = csv.DictWriter(open(D + 'wasp4_predictions.csv', 'w'), fieldnames=list(out[0]), lineterminator='\n'); w.writeheader(); w.writerows(out)
    for o in out: print(*o.values())
    Y = np.arange(2007.5, 2036.01, .25); fo = open(D + 'wasp4_difference.csv', 'w'); w = csv.writer(fo, lineterminator='\n'); w.writerow('year companion_minus_decay_s error_decay_s error_companion_s circular_minus_decay_s'.split()); K = []
    for y in Y: r = row(2451545 + (y - 2000) * yr); K.append((y, r['d'], np.hypot(r['eD'], r['eC']))); w.writerow(['%.2f' % y] + ['%.1f' % q for q in (r['d'], r['eD'], r['eC'], (r['circle'] - r['decay']) * DAY)])
    fo.close()
    N['difference_passes_30s'] = min(a[0] for a in K if a[0] > 2027 and a[1] > 30); N['difference_passes_3_errors'] = next((float(a[0]) for a in K if a[0] > 2027 and a[1] > 3 * a[2]), None)
    N['velocity_change_2020.98_to'] = {str(y): round(float(sum(b * (((y - 2000) * yr + 2451545 - ORG) / yr)**(j + 1) - b * (((20.98) * yr + 2451545 - ORG) / yr)**(j + 1) for j, b in enumerate(BF[0])))) for y in (2027, 2028)}
    N = {k: (float('%.4g' % v) if isinstance(v, (float, np.floating)) else v) for k, v in N.items()}; json.dump(N, open(D + 'wasp4_numbers.json', 'w'), indent=1); print(json.dumps(N))
if __name__ == '__main__': main()
