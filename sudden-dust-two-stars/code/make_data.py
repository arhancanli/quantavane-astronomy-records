"""Collects the numbers of both programs, of the visible light and of the checks into ../data/*.csv and ../data/numbers.json.
The first program's half-year values are read from its own output (jV.json), the second program's from its visit file (blind_visits.json)."""
import csv, json, os, sys, numpy as np
HQ = 'collisions/'; W = 'scratch/'; OUT = HQ + 'release/files/data/'
sys.path.insert(0, HQ + 'check2/code'); import c2_verdict as V
N = {}; YR = lambda mjd: 2000 + (mjd - 51544.5) / 365.25; STAR = dict(J085453='5524663853586024832', J195819='2072252760335820928')
def wr(name, head, rows):
    with open(OUT + name, 'w', newline='') as f: w = csv.writer(f); w.writerow(head); w.writerows(rows)
r4 = lambda x, n=4: '' if x is None or not np.isfinite(x) else round(float(x), n)
h = 1.4388e4; bb = lambda lam, T: 1 / lam**3 / (np.exp(h / lam / T) - 1)
# ---- infrared, both programs
J1 = {q['id'][:7]: q for q in json.load(open(HQ + 'data/jV.json')) if q['id'].startswith(tuple(STAR))}; K = json.load(open(HQ + 'check2/data/KEY_SEALED.json')); D = json.load(open(HQ + 'check2/data/blind_visits.json')); P = {r['name']: r['id'] for r in K if r['kind'] == 'claim'}
rows = []; T0 = dict(J195819=(6675.28, 2017.6), J085453=(6048.62, 2018.5)); LG = json.load(open(HQ + 'check2/data/gaia_lc.json')); dust = []
for s in STAR:
    for x in J1[s]['ser']: rows.append((s, 'first', r4(YR(x[0]), 3), r4(x[1], 3), r4(x[2], 3), r4(x[3], 3), r4(x[4], 3), int(x[5])))
    v = V.visits(D[P[s]])
    for d in v: rows.append((s, 'second', r4(d['t'], 3), r4(d[1]['m'], 3) if 1 in d else '', r4(d[1]['e'], 3) if 1 in d else '', r4(d[2]['m'], 3), r4(d[2]['e'], 3), d[2]['n']))
    Ts, tc = T0[s]; q = [d for d in v if d['t'] < tc]; q1 = np.median([d[1]['f'] for d in q if 1 in d]); q2 = np.median([d[2]['f'] for d in q]); s1 = np.std([d[1]['f'] for d in q if 1 in d]) / q1; s2 = np.std([d[2]['f'] for d in q]) / q2
    m1 = np.median([d[1]['m'] for d in q if 1 in d]); m2 = np.median([d[2]['m'] for d in q]); N[s] = dict(quiet_W1_mag=m1, quiet_W2_mag=m2, quiet_W1_scatter_pct=100 * s1, quiet_W2_scatter_pct=100 * s2, n_quiet_visits=len(q), n_visits=len(v), quiet_colour=m1 - m2)
    pk = min((d for d in v if d['t'] > tc and 1 in d), key=lambda d: d[2]['m']); N[s].update(second_peak_t=pk['t'], second_peak_W1=m1 - pk[1]['m'], second_peak_W2=m2 - pk[2]['m'], second_last_W2=m2 - v[-1][2]['m'], last_t=v[-1]['t'], W2_factor=pk[2]['f'] / q2)
    N[s].update(first_peak_W1=J1[s]['d1'], first_peak_W2=J1[s]['d2'], first_T=J1[s]['T'], first_sig=J1[s]['sig'], first_last_W2=J1[s]['b2'] - J1[s]['ser'][-1][3], first_quiet_W2=J1[s]['b2'])
    for d in v:
        if d['t'] < tc or 1 not in d: continue
        x1, x2 = d[1]['f'] - q1, d[2]['f'] - q2; e1, e2 = np.hypot(d[1]['ef'], q1 * max(s1, .01) / 2), np.hypot(d[2]['ef'], q2 * max(s2, .01) / 2); g = np.random.default_rng(2); z = (x2 + e2 * g.normal(size=1500)) / np.maximum(x1 + e1 * g.normal(size=1500), 1e-6); t = [V.temp(a) for a in np.percentile(z, [84, 50, 16])]
        Tm = min(max(t[1], 150), 3000); f = x2 / q2 * (bb(4.603, Ts) / bb(4.603, Tm)) * (Tm / Ts)**4; a = [y for y in LG[s] if abs(y[0] - d['t']) < .12]; m0 = np.median([y[1] for y in LG[s] if y[0] < min(tc, 2018.4)]); vis = 100 * (np.mean([y[1] for y in a]) / m0 - 1) if a else np.nan
        dust.append((s, r4(d['t'], 2), r4(100 * x1 / q1, 1), r4(100 * x2 / q2, 1), r4(x1, 3), r4(x2, 3), r4(t[1], 0), r4(t[0], 0), r4(t[2], 0), r4(100 * f, 2), r4(vis, 1), r4(vis / (100 * f), 1)))
        if d is pk: N[s].update(T=t[1], T_lo=t[0], T_hi=t[2], share_pct=100 * f)
wr('infrared_halfyear.csv', ['star', 'program', 'year', 'W1_mag', 'W1_err', 'W2_mag', 'W2_err', 'n_exposures'], rows)
wr('dust_by_visit.csv', ['star', 'year', 'W1_rise_pct', 'W2_rise_pct', 'extra_W1_mJy', 'extra_W2_mJy', 'T_K', 'T_low_K', 'T_high_K', 'dust_over_star_pct', 'gaia_visible_rise_pct', 'visible_over_dust'], dust)
DB = {(x[0], x[1]): x for x in dust}
for s in STAR:
    for x in dust:
        if x[0] == s: N[s]['v%.2f' % x[1]] = dict(W1=x[2], W2=x[3], eW1=x[4], eW2=x[5], T=x[6], Tlo=x[7], Thi=x[8], share=x[9], vis=x[10] if x[10] != '' else None, ratio=x[11] if x[11] != '' else None)
# ---- star, dust mass, distance of black grains; the distance uses Gaia's correction of the parallax (version 1 did not). The marks of the exposures are added by first_program/artefact_marks.py, run after this program
AU = 1.495978707e11; RS = 6.957e8; SB = 5.670374e-8; G = {r['source_id']: r for r in csv.DictReader(open(W + 'c2b/gaia_gaia_source.csv'))}; rad = dict(J085453=1.09, J195819=1.46); srow = []
for s, i in STAR.items():
    g = G[i]; T = float(g['teff']); L = 4 * np.pi * (rad[s] * RS)**2 * SB * T**4; n = N[s]; A = n['share_pct'] / 100 * L / (4 * SB * n['T']**4); vol = 4 / 3 * 1e-6 * A; n.update(dust_area_AU2=A / AU**2, dust_volume_km3=vol / 1e9, ball_km=2 * (3 * vol / 4 / np.pi)**(1 / 3) / 1e3, dust_mass_1e17kg=vol * 2500 / 1e17, black_dist_AU=rad[s] * RS / 2 * (T / n['T'])**2 / AU, lum_sun=L / 3.828e26, G=float(g['phot_g_mean_mag']), teff=T, radius=rad[s], dist_pc=1000 / (float(g['parallax']) - float(g['tentative_parallax_bias'])), parallax_correction=float(g['tentative_parallax_bias']), ruwe=float(g['ruwe']), rv=float(g['radial_velocity']), rv_err=float(g['radial_velocity_error']), ra=float(g['ra']), dec=float(g['dec']), pmra=float(g['pmra']), pmdec=float(g['pmdec']), parallax=float(g['parallax']), logg=float(g['logg']))
    srow.append((s, i, g['ra'], g['dec'], g['ref_epoch'], g['parallax'], g['parallax_error'], r4(float(g['tentative_parallax_bias'])), r4(n['dist_pc'], 1), g['pmra'], g['pmdec'], g['phot_g_mean_mag'], g['bp_rp'], g['ruwe'], g['radial_velocity'], g['radial_velocity_error'], g['teff'], g['logg'], rad[s]))
wr('stars.csv', ['star', 'gaia_dr4', 'ra_deg', 'dec_deg', 'epoch', 'parallax_mas', 'parallax_err', 'parallax_correction_mas', 'distance_pc', 'pmra_mas_yr', 'pmdec_mas_yr', 'G_mag', 'bp_rp', 'ruwe', 'rv_km_s', 'rv_err', 'teff_K', 'logg', 'radius_Rsun'], srow)
# ---- visible light, Gaia
gr = []
for s in STAR:
    a = np.array(LG[s], float); q = a[:, 0] < dict(J195819=2017.6, J085453=2018.35)[s]; m = [np.nanmedian(a[q, k]) for k in (1, 3, 5)]
    for x in a: gr.append((s, round(x[0], 4)) + tuple(r4(y, 2) for y in (100 * (x[1] / m[0] - 1), 100 * x[2] / m[0], 100 * (x[3] / m[1] - 1), 100 * x[4] / m[1], 100 * (x[5] / m[2] - 1), 100 * x[6] / m[2])))
    c = lambda lo, hi: 100 * (np.nanmean(a[(a[:, 0] > lo) & (a[:, 0] < hi), 1]) / m[0] - 1); N[s].update(gaia_n=len(a), gaia_quiet_scatter_pct=148.3 * np.nanmedian(abs(a[q, 1] / m[0] - 1)), gaia_first=a[0, 0], gaia_last=a[-1, 0]); o = []
    if s == 'J085453':
        b = a[(a[:, 0] > 2018.45) & (a[:, 0] < 2018.6)]; bq = a[(a[:, 0] > 2018.2) & (a[:, 0] < 2018.45)]; N[s].update(gaia_last_quiet=bq[:, 0].max(), gaia_first_bright=b[:, 0].min(), gaia_jump=100 * (np.nanmean(b[:, 1]) / m[0] - 1), gaia_end=c(a[-1, 0] - .15, 2021))
    else: N[s].update(gaia_201789=c(2017.8, 2018.1), gaia_2018half=c(2018.3, 2018.45), gaia_2018end=c(2018.5, 2019.0), gaia_max=max(100 * (np.nanmean(z[:, 1]) / m[0] - 1) for z in np.split(a[a[:, 0] > 2018.45], np.where(np.diff(a[a[:, 0] > 2018.45][:, 0]) > .06)[0] + 1)))
    p = a[:, 0] > 2018.5
    for k, w in zip((0, 1, 2), ('G', 'BP', 'RP')): z = a[p, 2 * k + 1] / m[k] - 1; z = z[abs(z - np.nanmedian(z)) < 4 * 1.483 * np.nanmedian(abs(z - np.nanmedian(z)))]; N[s]['after_' + w] = 100 * np.nanmedian(z); N[s]['after_%s_err' % w] = 100 * 1.25 * np.hypot(np.nanstd(z) / np.sqrt(len(z)), 1.483 * np.nanmedian(abs(a[q, 2 * k + 1] / m[k] - 1)) / np.sqrt(q.sum()))
    n = N[s]; n['blue_red'] = n['after_BP'] / n['after_RP']; n['blue_red_err'] = n['blue_red'] * np.hypot(n['after_BP_err'] / n['after_BP'], n['after_RP_err'] / n['after_RP'])
wr('gaia_visible.csv', ['star', 'year', 'G_change_pct', 'G_err', 'BP_change_pct', 'BP_err', 'RP_change_pct', 'RP_err'], gr)
# ---- velocities of J195819
R = json.load(open(W + 'c2b/gaia5.json'))['J195819|Spectroscopy/RvsEpochParametersSingle']; v = sorted((2010 + float(np.atleast_1d(x['obs_time_rv'])[0]) / 365.25, x['radial_velocity'], x['radial_velocity_error'], x['outlier_status']) for x in R); wr('velocities_TYC3137.csv', ['year', 'rv_km_s', 'rv_err', 'gaia_outlier_mark'], [(round(a, 3), round(b, 2), round(c, 2), d) for a, b, c, d in v])
for k, f in (('before', lambda t: t < 2017.6), ('after', lambda t: t > 2017.8)):
    z = np.array([(b, c) for a, b, c, d in v if f(a) and d == 0]); w = z[:, 1]**-2.; N['J195819'].update({'rv_' + k: (z[:, 0] * w).sum() / w.sum(), 'rv_%s_err' % k: w.sum()**-.5, 'rv_%s_n' % k: len(z)})
# ---- places
b = {n: json.load(open(HQ + f'results/img_{n}.json')) for n in STAR}; o = {r['name']: r for r in csv.DictReader(open(HQ + 'check2/opened.csv'))}; pr = []
for s in STAR:
    for k in ('w1', 'w2'): x = b[s][k]['off_star']; pr.append((s, 'first', 'difference picture', k.upper(), r4(x[0], 3), r4(x[1], 3), r4(np.hypot(*x), 2), r4(np.mean(b[s][k]['fit']), 2))); N[s]['first_off_' + k] = np.hypot(*x); N[s]['first_fit_' + k] = np.mean(b[s][k]['fit'])
    for k in ('W1', 'W2'): pr.append((s, 'second', 'yearly pictures', k, '', '', o[s][f'img_{k}_off'], '')); N[s]['second_off_' + k.lower()] = float(o[s][f'img_{k}_off'])
    pr.append((s, 'second', 'catalogue positions', 'W1+W2', '', '', r4(float(o[s]['cat_off']), 2), r4(float(o[s]['cat_eoff']), 2))); N[s].update(cat_off=float(o[s]['cat_off']), cat_err=float(o[s]['cat_eoff']), second_sig=float(o[s]['sig']))
wr('place_of_new_light.csv', ['star', 'program', 'method', 'band', 'east_arcsec', 'north_arcsec', 'distance_arcsec', 'fit_error_arcsec'], pr)
# ---- blind test
o = list(csv.DictReader(open(HQ + 'check2/opened.csv'))); keep = ['id', 'kind', 'name', 'gaia_dr4', 'G', 'lc_verdict', 'sig', 't_before', 't_after', 'dW1', 'dW2', 'T', 'T_lo', 'T_hi', 'cat_off', 'cat_eoff', 'img_W2', 'img_W2_off', 'img_W1', 'img_W1_off']; wr('blind_test.csv', keep, [[r[k] for k in keep] for r in o]); c = lambda k, l=None: sum(r['kind'] == k and (l is None or r['lc_verdict'] == l) for r in o); kinds = sorted({r['kind'] for r in o}); N['blind'] = {k: dict(n=c(k), rise=c(k, 'RISE ON STAR'), quiet=c(k, 'QUIET'), nodata=c(k, 'NO DATA')) for k in kinds}; N['blind']['total'] = len(o)
# ---- the search
fa = json.load(open(HQ + 'results/fa_sum.json')); t = fa['tot']; inj = fa['inj']; wr('injection_test.csv', ['rise_pct', 'W2_mag', 'n_injected', 'n_found'], sorted((int(100 * float(k.split('_')[0])), int(k.split('_')[1]), *x) for k, x in inj.items())); eff = lambda a, m: 100 * inj[f'{a}_{m}'][1] / inj[f'{a}_{m}'][0]
N['search'] = dict(sky_usable=t['stars'], sky_pass=t['pass'], shuffled=t['shuffled stars'], shuffled_pass=t['shuffled pass'], one_in=round(t['shuffled stars'] / t['shuffled pass'], -2), e20_9=eff('0.2', 9), e20_11=eff('0.2', 11), e20_12=eff('0.2', 12), e40_11=eff('0.4', 11), e40_13=eff('0.4', 13), e40_14=eff('0.4', 14), e80_13=eff('0.8', 13), e80_14=eff('0.8', 14), e80_15=eff('0.8', 15))
# ---- visible light, ASAS-SN
a = json.load(open(W + 'rel/asas_out.json')); b = json.load(open(W + 'rel/asas_bands.json')); q = []
for s in STAR:
    if s == 'J195819': q += [(s, 'V and g tied', 'before the event', r4(x[0], 2), r4(x[1], 2), x[3], *(x[4] + [''] * 4)[:4]) for x in a[s]]
    for band in 'Vg': q += [(s, band, b[s][band]['zero'], r4(x[0], 2), x[1], x[2], *(x[3] + [''] * 4)[:4]) for x in b[s][band]['rows']]
    N[s]['asas'] = dict(b[s]['nights'], quiet_tenday_lowest=b[s]['quiet_tenday_lowest'], scatter_V=b[s]['V']['scatter'], scatter_g=b[s]['g']['scatter']); N[s]['asas'].update({'V%.2f' % x[0]: x[1] for x in b[s]['V']['rows']}); N[s]['asas'].update({'g%.2f' % x[0]: x[1] for x in b[s]['g']['rows']})
z = a['J195819']; N['J195819']['asas'].update({'t%.2f' % x[0]: x[1] for x in z}); e = np.array([y for x in z for y in x[4]]); N['J195819']['asas']['scatter_tied'] = float(e.std()); N['J195819']['asas']['late_min'] = min(x[1] for x in z if x[0] > 2021.4); N['J195819']['asas']['late_max'] = max(x[1] for x in z if x[0] > 2021.4); y = [x[1] for x in b['J085453']['g']['rows']]; N['J085453']['asas']['g_min'] = min(y); N['J085453']['asas']['g_max'] = max(y); N['J195819']['asas']['g_late_absmax'] = max(abs(x[1]) for x in b['J195819']['g']['rows'] if x[0] > 2021.4)
wr('asassn_halfyear.csv', ['star', 'band', 'zero_level', 'year', 'change_pct', 'n_exposures', 'quiet_star_1_pct', 'quiet_star_2_pct', 'quiet_star_3_pct', 'quiet_star_4_pct'], q)
# ---- after 2024: SPHEREx (one program) and TESS
N['J195819']['spherex'] = json.load(open(W + 'rel/spx_sum.json')); r = list(csv.reader(open(W + 'rel/spx_out.csv'))); wr('spherex_TYC3137.csv', r[0], r[1:]); q = [o for o in json.load(open(HQ + 'check2/data/spx_out.json')) if o[0] == 'J085453']; wr('spherex_J085453.csv', ['year', 'wavelength_um', 'rise', 'field_scatter'], [[round(x, 4) for x in o[1:]] for o in sorted(q, key=lambda o: o[1])]); q = np.array([o[1:] for o in q]); N['J085453']['spherex'] = {}
for y, lo, hi in (('2025', 2025, 2025.95), ('2026', 2025.95, 2027)):
    for k, l0, l1 in (('short', 2.4, 3.8), ('long', 4.2, 5.05)): z = q[(q[:, 0] >= lo) & (q[:, 0] < hi) & (q[:, 1] >= l0) & (q[:, 1] < l1), 2]; N['J085453']['spherex'][k + y] = dict(n=len(z), rise=100 * np.median(z), err=125 * 1.48 * np.median(abs(z - np.median(z))) / np.sqrt(len(z)))
if os.path.exists(W + 'rel/tess_out.json'):
    t = json.load(open(W + 'rel/tess_out.json')); wr('tess_TYC3137.csv', ['sector', 'year', 'change_pct', 'scatter_of_similar_stars_pct'], [(a, round(b, 2), round(c, 2), round(d, 2)) for a, b, c, d in t]); e = [x[2] for x in t if x[0] < 27]; l = [x[2] for x in t if x[0] > 27]; N['J195819']['tess'] = dict(early=float(np.mean(e)), late_lo=min(l), late_hi=max(l), scatter=float(np.median([x[3] for x in t])), n=len(t))
json.dump(N, open(OUT + 'numbers.json', 'w'), indent=1, default=float); print(json.dumps(N, default=lambda x: round(float(x), 4))[:9000])
