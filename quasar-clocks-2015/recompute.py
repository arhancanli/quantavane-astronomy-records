"""Computes the numbers of the paper from the tables in data/ and results/. Needs only numpy.
usage: python recompute.py      (about a minute; check_numbers.py uses it to check the text)
The first part goes from the 10-day light curves, the published curves and the forecasts to the answer of the first program.
The formulas are those of programs/first (bhp_core.py), written again here."""
import csv, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SEGMENTS = [(56860., 58868.), (58868., 63000.)]

def table(name):
    with open(os.path.join(HERE, name), newline='') as f:
        return list(csv.DictReader(f))

def median_scatter(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(abs(x - np.median(x)))

def wrap(x):
    return (np.asarray(x) + .5) % 1 - .5

def gaussian_limit(centre, width, q=.95, response=1.):
    """share x between 0 and 1, all values equally likely before the test: point below which x lies with probability q"""
    x = np.linspace(0, 1, 20001)
    p = np.exp(-.5 * ((centre - x * response) / width) ** 2)
    c = np.cumsum(p)
    return float(x[np.searchsorted(c / c[-1], q)])

# ---------------------------------------------------------------- first program
CURVES = {int(r['n']): r for r in table('data/published_curves.csv')}
SUMMARY = {(r['kind'], int(r['n'])): r for r in table('data/lightcurve_summary.csv')}
BINS = {}
for r in table('data/binned_curves_10day.csv'):
    BINS.setdefault((r['kind'], int(r['n'])), []).append((float(r['MJD']), float(r['change_mag']), float(r['error_mag']), r['survey'] == 'ztf_r'))
DRAWS = {}
for r in table('data/forecast_draws.csv'):
    DRAWS.setdefault(int(r['n']), []).append((float(r['frequency_per_day']), float(r['a_mag']), float(r['b_mag'])))
DRAWS = {k: np.array(v) for k, v in DRAWS.items()}

def fit_segment(t, y, e, s, noise, P, tm):
    """generalised least squares: one zero point per survey, a cos + b sin at the published period and date; a > 0 is bright at the published date"""
    amp, tau, extra = noise
    C = amp ** 2 * np.exp(-abs(t[:, None] - t[None]) / tau) + np.diag(e ** 2 + np.where(s, extra[1], extra[0]) ** 2)
    x = 2 * np.pi * (t - tm) / P
    H = np.column_stack([(s == u).astype(float) for u in np.unique(s)] + [-np.cos(x), -np.sin(x)])
    L = np.linalg.cholesky(C); U = np.linalg.solve(L, H); v = np.linalg.solve(L, y)
    K = np.linalg.inv(U.T @ U)
    return (K @ (U.T @ v))[-2:], K[-2:, -2:]

def coherence(D, t, P, tm):
    ph = 2 * np.pi * D[:, :1] * (t - tm)[None] - np.arctan2(D[:, 2], D[:, 1])[:, None]
    return float(np.cos(ph - 2 * np.pi * ((t - tm) / P)[None]).mean())

def rows(kind='candidate', use='both', curve='drawn', only=None):
    out = []
    for n in range(1, 112):
        if (kind, n) not in SUMMARY: continue
        q, c = SUMMARY[(kind, n)], CURVES[n]
        if use == 'gaia': noise = (float(q['flicker_mag_gaia_only'] or 0), float(q['flicker_days_gaia_only'] or 0), [float(q['extra_noise_gaia_only_mag'] or 0)] * 2)
        else: noise = (float(q['flicker_mag']), float(q['flicker_days']), [float(q['extra_noise_gaia_mag']), float(q['extra_noise_ztf_mag'] or 0)])
        if not noise[0]: continue
        P, tm, A = float(c['P_d']), float(c['date_of_maximum_MJD']), float(c['half_amplitude_mag'])
        if curve == 'table': P, tm, A = float(c['period_2015_d']), float(c['date_of_maximum_with_2015_period_MJD']), float(c['half_amplitude_with_2015_period_mag'])
        B = np.array(BINS[(kind, n)], float)
        if use == 'gaia': B = B[B[:, 3] == 0]
        if len(B) < 15: continue
        for i, (lo, hi) in enumerate(SEGMENTS):
            if only is not None and i != only: continue
            b = B[(B[:, 0] >= lo) & (B[:, 0] < hi)]
            for u in np.unique(b[:, 3]):
                if (b[:, 3] == u).sum() < 4: b = b[b[:, 3] != u]
            if len(b) < 12: continue
            ab, C = fit_segment(b[:, 0], b[:, 1], b[:, 2], b[:, 3] == 1, noise, P, tm)
            k = coherence(DRAWS[n], b[:, 0], P, tm)
            if k >= .1: out.append((n, ab[0], ab[1], C[0, 0], C[1, 1], C[0, 1], A, k))
    return np.array(out)

def F_of(R, phase=None):
    """weighted mean of a/A; 1 = every quasar keeps the published time perfectly, 0 = none"""
    c, s = (1., 0.) if phase is None else (np.cos(phase[R[:, 0].astype(int)]), np.sin(phase[R[:, 0].astype(int)]))
    a = c * R[:, 1] + s * R[:, 2]; v = c * c * R[:, 3] + s * s * R[:, 4] + 2 * c * s * R[:, 5]
    w = 1 / (v / R[:, 6] ** 2 + .04)
    return (R[:, 7] * a / R[:, 6] * w).sum() / (R[:, 7] ** 2 * w).sum()

def answer(R, rng, trials=4000):
    F = F_of(R); N = np.array([F_of(R, rng.uniform(0, 2 * np.pi, 112)) for _ in range(trials)])
    objects = np.unique(R[:, 0]); B = []
    for _ in range(trials // 2):
        m = np.bincount(rng.integers(0, len(objects), len(objects)), minlength=len(objects))[np.searchsorted(objects, R[:, 0])]
        w = m / (R[:, 3] / R[:, 6] ** 2 + .04); B.append((R[:, 7] * R[:, 1] / R[:, 6] * w).sum() / (R[:, 7] ** 2 * w).sum())
    return dict(F=float(F), false=float(N.mean()), width=float(N.std()), p=float((N >= F).mean()), boot=float(np.std(B)), objects=len(objects), pieces=len(R))

# ---------------------------------------------------------------- check program
def slope(num, den):
    """mean of (later light change / forecast light change), weights from the errors plus a spread of 0.4 from quasar to quasar"""
    num, den = np.asarray(num, float), np.asarray(den, float); w = 1 / (1 / den + .16)
    return float((w * num / den).sum() / w.sum())

def scores(kind, first=None):
    S = {}
    for r in table('results/check_program_scores.csv'):
        if r['kind'] == kind and (first is None or int(r['rank_by_hash']) < first):
            S.setdefault(int(r['n']), {})[int(r['version'])] = (float(r['ln_factor']), float(r['in_phase_num']), float(r['in_phase_den']), int(r['true_phase']))
    n = sorted(S); V = np.array([[S[k][i] for i in range(8)] for k in n])
    true = V[V[:, :, 3] == 1]; false = V[V[:, :, 3] == 0].reshape(len(n), 7, 4)
    return n, true, false

def blind(kind, rng, first=None, trials=4000):
    n, T, Q = scores(kind, first); m = len(n); i = np.arange(m)
    s = slope(T[:, 1], T[:, 2]); f = np.array([slope(q[:, 1], q[:, 2]) for q in (Q[i, rng.integers(0, 7, m)] for _ in range(trials))])
    j = rng.integers(0, m, (20000, m)); w = 1 / (1 / T[:, 2] + .16); b = (w * T[:, 1] / T[:, 2])[j].sum(1) / w[j].sum(1)
    return dict(n=m, slope=s, error=float(np.std(b)), false=float(f.mean()), false_width=float(f.std()), p=float((f >= s).mean()),
                above=int((T[:, 0] > np.log(10)).sum()), above_false=float((Q[:, :, 0] > np.log(10)).sum(0).mean()))

def everything():
    rng = np.random.default_rng(20261224); o = {}
    # reading of the curves
    c = list(CURVES.values()); f = lambda k: np.array([float(r[k]) for r in c]); mid = (f('curve_start_MJD') + f('curve_end_MJD')) / 2
    d = lambda T: wrap((T - f('date_of_maximum_second_MJD')) / f('P_second_d') - (T - f('date_of_maximum_MJD')) / f('P_d'))
    o['curves'] = len(c); o['read_mid'] = float(abs(d(mid)).max()); o['read_2022'] = float(abs(d(59900.)).max())
    o['A_median'] = float(np.median(f('half_amplitude_mag'))); o['A_range'] = (float(f('half_amplitude_mag').min()), float(f('half_amplitude_mag').max()))
    o['P_range'] = (float(f('P_d').min()), float(f('P_d').max())); o['P_median'] = float(np.median(f('P_d')))
    r = f('P_d') / f('period_2015_d') - 1; o['P_off3'] = int((abs(r) > .03).sum()); o['P_off10'] = int((abs(r) > .10).sum()); o['P_table_median'] = float(np.median(f('period_2015_d')))
    q = table('results/phase_against_crts_fits.csv'); x = np.array([float(r['phase_difference_cycles']) for r in q]); o['crts'] = (len(x), float(np.median(x)), float(median_scatter(x)), float(abs(x).max()))
    # light curves
    for k in ('candidate', 'ordinary'):
        S = [r for (kk, n), r in SUMMARY.items() if kk == k]; z = [int(r['ztf_points']) for r in S if int(r['ztf_points'])]
        o['lc_' + k] = dict(n=len(S), gaia=sum(int(r['gaia_transits']) > 0 for r in S), ztf=len(z), transits=float(np.median([int(r['gaia_transits']) for r in S])), points=float(np.median(z)), flicker=float(np.median([float(r['flicker_mag']) for r in S])), last=max(float(r['last_bin_MJD']) for r in S), first=min(float(r['first_bin_MJD']) for r in S))
    # do Gaia and ZTF see the same changes where they overlap? pairs of averages less than 15 days apart
    q = []
    for n in range(1, 112):
        B = np.array(BINS[('candidate', n)], float); g, z = B[B[:, 3] == 0], B[B[:, 3] == 1]
        if not len(z): continue
        P = np.array([(x[1], z[j, 1]) for x in g for j in [int(np.argmin(abs(z[:, 0] - x[0])))] if abs(z[j, 0] - x[0]) < 15])
        if len(P) >= 6: q.append(np.corrcoef(P.T)[0, 1])
    o['overlap'] = (len(q), float(np.median(q)))
    # first program
    o['first'] = answer(rows(), rng); o['first_gaia'] = answer(rows(use='gaia'), rng); o['first_after2020'] = answer(rows(only=1), rng); o['first_table_period'] = answer(rows(curve='table'), rng); o['first_ordinary'] = answer(rows('ordinary'), rng)
    keep = {int(r['n']) for r in table('data/kept_by_foustoul_2025.csv')}; R = rows(); o['first_kept26'] = answer(R[[int(n) in keep for n in R[:, 0]]], rng)
    q = table('results/first_program_simulated_classes.csv'); g = lambda t, l, s, key: np.array([float(r[key]) for r in q if r['test'] == t and r['light_curves'] == l and r['flicker_mag'] == s])
    x = g('first statistic', 'sine', '0.12', 'F'); o['response'] = (float(x.mean()), float(x.std()), len(x)); o['response_weak'] = float(g('end to end', 'sine', '0.07', 'F').mean())
    o['sim_drw'] = (float(g('first statistic', 'drw', '0.12', 'F').mean()), float(g('first statistic', 'drw', '0.12', 'F').std())); o['sim_steep'] = (float(g('first statistic', 'steep', '0.12', 'F').mean()), float(g('first statistic', 'steep', '0.12', 'F').std()))
    o['mixture_response'] = float(g('end to end', 'sine', '0.12', 'mixture_share').mean()); o['wrongly_excluded'] = float(g('end to end', 'sine', '0.12', 'fraction_excluded_at_ln_minus3').mean())
    F, s = o['first']['F'], max(o['first']['width'], o['first']['boot']); m, u, _ = o['response']; o['share'] = (F / m, float(np.hypot(s, abs(F) * u / m) / m)); o['limit_first'] = gaussian_limit(*o['share']); o['limit_first_expected'] = gaussian_limit(0, o['share'][1])
    x = {r['what']: r for r in table('results/first_program_other_numbers.csv')}; o['other'] = {k: (float(v['value']), float(v['error'] or 0)) for k, v in x.items()}
    q = table('results/star_control.csv'); o['stars'] = (len(q), sum(abs(float(r['phase_off_from_catalogue_cycles'])) < .15 for r in q), sum(abs(float(r['phase_off_from_gaia_prediction_cycles'])) < .15 for r in q), max(abs(float(r['period_gaia_d']) / float(r['period_catalogue_d']) - 1) for r in q if abs(float(r['phase_off_from_gaia_prediction_cycles'])) < .15))
    o['draw_error'] = []
    for T in (57800., 59900., 60900.):
        w = [median_scatter(wrap(T * D[:, 0] - tm * D[:, 0] - np.arctan2(D[:, 2], D[:, 1]) / (2 * np.pi) - (T - tm) / P)) for n in CURVES for D, tm, P in [(DRAWS[n], float(CURVES[n]['date_of_maximum_MJD']), float(CURVES[n]['P_d']))]]; o['draw_error'].append(float(np.median(w)))
    # check program
    o['check'] = blind('candidate', rng); o['blind_candidate'] = blind('candidate', rng, 40); o['blind_ordinary'] = blind('ordinary', rng, 40); o['check_ordinary'] = blind('ordinary', rng)
    n, T, _ = scores('candidate'); k = [i for i, a in enumerate(n) if a in keep]; o['check_kept26'] = (slope(T[k, 1], T[k, 2]), float(np.std([slope(T[j, 1], T[j, 2]) for j in (rng.choice(k, len(k)) for _ in range(3000))])))
    far = [i for i, a in enumerate(n) if abs(float(SUMMARY[('candidate', a)]['G_mag']) - float(CURVES[a]['V_2015'])) > .6]; k = [i for i in range(len(n)) if i not in far]; o['without_far'] = (len(far), slope(T[k, 1], T[k, 2]))
    W = {}; err = o['check']['error']
    for r in table('results/check_program_simulated_classes.csv'): W.setdefault(r['world'], []).append({a: float(b) for a, b in r.items() if a != 'world'})
    for w, L in W.items():
        z = {a: float(np.mean([q[a] for q in L])) for a in L[0]}; z['spread'] = float(np.std([q['slope'] for q in L])); z['rounds'] = len(L)
        z['seen'] = gaussian_limit(o['check']['slope'], err, response=z['slope']); z['expected'] = gaussian_limit(0, err, response=z['slope']); W[w] = z
    o['worlds'] = W
    V = {}
    for r in table('results/check_program_after_2020.csv'): V.setdefault(int(r['version']), []).append((float(r['ln_factor']), float(r['in_phase_num']), float(r['in_phase_den'])))
    A = np.array(V[0]); f = [slope(np.array(V[i])[:, 1], np.array(V[i])[:, 2]) for i in range(1, 21)]; o['check_after2020'] = dict(n=len(A), slope=slope(A[:, 1], A[:, 2]), error=float(np.std([slope(A[j, 1], A[j, 2]) for j in (rng.integers(0, len(A), len(A)) for _ in range(3000))])), false=float(np.mean(f)), false_width=float(np.std(f)))
    # flicker that looks regular
    q = table('results/flicker_as_regular.csv'); x = np.array([float(r['share_as_regular']) for r in q]); N = sum(int(r['curves_as_regular']) for r in q); o['flicker'] = dict(median=float(np.median(x)), mean=float(x.mean()), of_all=243500 * float(x.mean()), two=243500 * float(np.mean([float(r['share_as_regular_two_cycles']) for r in q])), two_share=sum(int(r['of_them_two_cycles_or_more']) for r in q) / N, shortest=sum(int(r['of_them_at_1.5_cycles']) for r in q) / N, cycles=float(np.median([float(r['cycles_old_curve']) for r in q])), crts=float(np.median([float(r['cycles_CRTS_part']) for r in q])))
    # gravitational waves: how the predicted power is shared out, equal mass ratios, circular orbits
    z, P = f_('z'), f_('period_2015_d'); M = np.array([float(r['logMBH_2015'] or 'nan') for r in c]); o['masses'] = int(np.isfinite(M).sum()); M = np.where(np.isfinite(M), M, np.nanmedian(M))
    dist = np.array([np.trapezoid(1 / np.sqrt(.3 * (1 + x) ** 3 + .7), x) if hasattr(np, 'trapezoid') else np.trapz(1 / np.sqrt(.3 * (1 + x) ** 3 + .7), x) for x in (np.linspace(0, a, 300) for a in z)])
    h = 10 ** (10 / 3 * (M - 9)) * ((1 + z) / P) ** (4 / 3) / dist ** 2; h /= h.sum(); o['loudest'] = (c[int(np.argmax(h))]['name'], float(h.max()), float(np.sort(h)[::-1][:10].sum()))
    return o

def f_(k): return np.array([float(r[k]) for r in CURVES.values()])

if __name__ == '__main__':
    for k, v in everything().items():
        if isinstance(v, dict) and k in ('worlds', 'other'):
            for a, b in v.items(): print(k, '|', a, '|', {i: round(j, 3) for i, j in b.items()} if isinstance(b, dict) else tuple(round(j, 3) for j in b))
        else: print(k, '|', {i: round(j, 4) for i, j in v.items()} if isinstance(v, dict) else v)
