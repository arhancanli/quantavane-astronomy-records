"""Period change, tidal strength and the share of planets that fall in as strongly as WASP-12 b.

Reads  ../data/transit_times.csv and ../data/planets.csv
Writes ../data/results.csv, ../data/sample_cuts.csv and ../data/numbers.json
Run:   python3 fit_periods.py          (numpy and scipy; about ten minutes on one core)

Model: mid-time = T0 + P E + (1/2) P (dP/dt) E^2.  Published times and times measured here each get
their own extra scatter, found from the data.  The error of dP/dt is the larger of two numbers: the
formal error of the fit, and half the 16-84 per cent range when whole papers (or whole TESS sectors)
are drawn again with replacement.
"""
import csv, json, os, sys
import numpy as np
from scipy.optimize import minimize
from scipy.stats import beta, chi2, norm
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', '')
YEAR_MS = 365.25 * 86400 * 1e3          # dimensionless dP/dt to ms per year
Q0 = 1.75e5                             # tidal quality factor of WASP-12 (Yee et al. 2020)
MJUP = 9.5458e-4                        # Jupiter mass in solar masses
NDRAW = 1000
LEFT = 3 / 13                           # time left = 3/13 P/|dP/dt|, because dP/dt goes like a^-5, that is P^(-10/3); 2/13 belongs to a/|da/dt|

def read(name): return list(csv.DictReader(open(D + name)))

def fit(E, t, e, grp, clip=5):
    """quadratic fit; e in seconds; returns dP/dt and its formal error in ms/yr, chi2, number used"""
    keep = np.ones(len(E), bool); t0 = t.mean(); P0 = np.polyfit(E, t, 1)[0]; U = np.unique(grp); idx = np.searchsorted(U, grp)
    def solve(lj, g):
        v = e**2 + np.exp(2 * np.asarray(lj))[idx]; Em = np.average(E[g], weights=1 / v[g])
        X = np.vander((E - Em) / 1e3, 3, increasing=True); y = (t - t0 - (E - Em) * P0) * 86400; W = 1 / v[g]
        C = np.linalg.inv(X[g].T @ (X[g] * W[:, None])); b = C @ (X[g].T @ (W * y[g])); r = y - X @ b
        return .5 * ((r[g]**2 * W).sum() + np.log(v[g]).sum() - np.linalg.slogdet(C)[1]), b, C, r, v
    lj = np.full(len(U), np.log(5.))
    for _ in range(6):
        o = minimize(lambda l: solve(np.clip(l, -3, 7), keep)[0] + .5 * ((l - 1.6)**2).sum() / 9, lj, method='Nelder-Mead', options=dict(xatol=.02, fatol=.01, maxiter=600))
        lj = np.clip(o.x, -3, 7); _, b, C, r, v = solve(lj, keep); new = abs(r) < clip * np.sqrt(v)
        if (new == keep).all(): break
        keep = new
    P = P0 + b[1] / 1e3 / 86400; f = 2 / 1e6 / (P * 86400) * YEAR_MS
    return dict(pd=f * b[2], e=f * np.sqrt(C[2, 2]), P=P, n=int(keep.sum()), res=r, sd=np.sqrt(v))

def resample(E, t, e, grp, src, n=NDRAW, seed=1):
    """spread of dP/dt when whole papers are drawn again with replacement"""
    g = np.random.default_rng(seed); S = np.unique(src); ix = {s: np.flatnonzero(src == s) for s in S}; X = []
    for _ in range(n):
        k = np.concatenate([ix[s] for s in g.choice(S, len(S))])
        if np.ptp(E[k]) < .5 * np.ptp(E) or len(np.unique(E[k])) < 5: continue
        try: X.append(fit(E[k], t[k], e[k], grp[k])['pd'])
        except Exception: pass
    if len(X) < n / 2: return None
    a = np.percentile(X, [16, 84]); return (a[1] - a[0]) / 2

def expected(m, ms, aR): return -(27 * np.pi / 2) / Q0 * (m * MJUP / ms) * aR**-5 * YEAR_MS      # ms/yr
def interval(k, n): return (100 * beta.ppf(.025, k, n - k + 1) if k else 0., 100 * beta.ppf(.975, k + 1, n - k))   # exact 95 per cent

def main():
    T = read('transit_times.csv'); out = []; N = {}
    for p in read('planets.csv'):
        R = [r for r in T if r['object'] == p['object'] and r['used'] == '1']; A = [r for r in T if r['object'] == p['object']]
        arr = lambda Q: (np.array([float(r['epoch']) for r in Q]), np.array([float(r['bjd_tdb']) for r in Q]), np.array([float(r['error_used_s']) for r in Q]), np.array([int(r['scatter_group']) for r in Q]), np.array([r['source'] for r in Q]))
        E, t, e, g, s = arr(R); f = fit(E, t, e, g); b = resample(E, t, e, g, s); er = max(f['e'], b or 0)
        x1 = expected(float(p['mass_jup']), float(p['star_mass_sun']), float(p['a_over_rstar'])); x2 = expected(float(p['mass_jup']), float(p['star_mass_sun']), float(p['a_over_rstar_own_fit']))
        sa = 5 * max(float(p['a_over_rstar_err_plus']), float(p['a_over_rstar_err_minus'])) / float(p['a_over_rstar'])
        o = dict(object=p['object'], in_sample=p['in_sample'], n_times=len(R), n_sources=len(np.unique(s)), first_year=2000 + (t.min() - 2451544.5) / 365.25, last_year=2000 + (t.max() - 2451544.5) / 365.25,
                 dpdt=f['pd'], dpdt_err=er, dpdt_err_formal=f['e'], dpdt_err_resampled=b, dpdt_first_program=float(p['dpdt_first_program']), dpdt_first_program_err=float(p['dpdt_first_program_err']),
                 dpdt_expected=x1, strength=f['pd'] / x1, strength_err=er / abs(x1), sigma_below_full=(1 - f['pd'] / x1) / (er / abs(x1)), sigma_below_half=(.5 - f['pd'] / x1) / (er / abs(x1)),
                 sigma_below_full_with_shape_error=(1 - f['pd'] / x1) / np.hypot(er / abs(x1), sa), chance_above_half=float(norm.sf((.5 - f['pd'] / x1) / (er / abs(x1)))), strength_own_shape=f['pd'] / x2, strength_own_shape_err=er / abs(x2), sigma_below_full_own_shape=(1 - f['pd'] / x2) / (er / abs(x2)),
                 life_at_wasp12_strength_myr=LEFT * f['P'] * 86400e3 / abs(x1) / 1e6)
        out.append(o)
        if len(A) != len(R): h = arr(A); N['dpdt_all_times_' + p['object']] = fit(*h[:4])['pd']
        print('%-11s n %3d  dP/dt %7.2f +- %5.2f (formal %.2f, resampled %s)  strength %.3f +- %.3f  own shape %.3f +- %.3f  below full %.1f (%.1f with shape error)  life %.3f Myr' % (o['object'], len(R), f['pd'], er, f['e'], 'none' if b is None else '%.2f' % b, o['strength'], o['strength_err'], o['strength_own_shape'], o['strength_own_shape_err'], o['sigma_below_full'], o['sigma_below_full_with_shape_error'], o['life_at_wasp12_strength_myr']), flush=True)
    fm = lambda v: '' if v is None else ('%.4g' % v if isinstance(v, float) and abs(v) < 1000 else ('%.1f' % v if isinstance(v, float) else v))
    w = csv.DictWriter(open(D + 'results.csv', 'w'), fieldnames=list(out[0]), lineterminator='\n'); w.writeheader(); w.writerows([{k: fm(v) for k, v in o.items()} for o in out])
    S = [o for o in out if o['in_sample'] == '1']; rest = [o for o in S if o['object'] not in ('WASP-12 b', 'WASP-4 b')]
    for lab, k in (('formal', 'dpdt_err_formal'), ('used', 'dpdt_err')):
        c = sum((o['dpdt'] / o[k])**2 for o in rest); N['chi2_rest_' + lab] = c; N['p_rest_' + lab] = float(chi2.sf(c, len(rest)))
    N['n_rest'] = len(rest); N['min_sigma_below_full'] = min(o['sigma_below_full'] for o in rest)
    for k, n in ((1, 13), (2, 13), (1, 12), (1, 10)): N['share_%d_of_%d' % (k, n)] = [100 * k / n, *interval(k, n)]
    cuts = []
    for shape, x, s in (('published', 'strength', 'strength_err'), ('own fit', 'strength_own_shape', 'strength_own_shape_err')):
        for c in (.2, .25, 1 / 3, .4, .5, .7):
            A = [o for o in out if o[s] <= c]; K = [o['object'] for o in A if o[x] > .5 and o[x] / o[s] > 3]; n = len(A); lo, hi = interval(1, n)
            cuts.append(dict(shape=shape, largest_strength_error='%.3f' % c, n_objects=n, strong_and_sure='; '.join(K), percent_1_of_n='%.1f' % (100 / n), low95='%.1f' % lo, high95='%.1f' % hi, objects='; '.join(o['object'] for o in A)))
    w = csv.DictWriter(open(D + 'sample_cuts.csv', 'w'), fieldnames=list(cuts[0]), lineterminator='\n'); w.writeheader(); w.writerows(cuts)
    for c in cuts: print(c['shape'], c['largest_strength_error'], c['n_objects'], c['strong_and_sure'], c['percent_1_of_n'], c['low95'], c['high95'])
    # illustration of a rate: one planet caught, seen over its remaining life, corrected for the chance to transit
    p = [q for q in read('planets.csv') if q['object'] == 'WASP-12 b'][0]; o = [q for q in out if q['object'] == 'WASP-12 b'][0]; aR = float(p['a_over_rstar']); k = float(p['radius_ratio_own_fit'])
    life = LEFT * float(p['period_d']) * 86400e3 / abs(o['dpdt']) / 1e6; roche = 2.16 * k * (float(p['star_mass_sun']) / (float(p['mass_jup']) * MJUP))**(1 / 3); lb = life * (1 - (roche / aR)**6.5); tr = (1 + k) / aR; n12, n116 = 778700, 504700
    r0 = 1 / (tr * life * 1e6 * n12); N.update(life_myr=life, life_breakup_myr=lb, breakup_at_star_radii=roche, transit_chance=tr, stars_g12=n12, stars_g116=n116, rate=r0, rate_high=1 / (tr * lb * 1e6 * n116), rate_factor_low=1 / .02532, rate_factor_high=5.572)
    N = {k: ([float('%.4g' % q) for q in v] if isinstance(v, list) else (float('%.4g' % v) if isinstance(v, float) else v)) for k, v in N.items()}; json.dump(N, open(D + 'numbers.json', 'w'), indent=1); print(json.dumps(N))
if __name__ == '__main__': main()
