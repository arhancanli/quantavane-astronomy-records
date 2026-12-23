"""Counts of shrinking and lengthening orbits, from the tables only. Writes numbers.json and figure.pdf. Needs numpy, matplotlib.
Usage: python3 analyse.py"""
import os, csv, gzip, json, numpy as np; from math import lgamma, log, exp, sqrt
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); N = {}; T = R + '/tables/'
rd = lambda f: list(csv.DictReader(gzip.open(T + f, 'rt') if f.endswith('gz') else open(T + f)))
def binom(a, b):                                                       # two-sided probability of so uneven a split if both were alike
    n = a + b; lp = [lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) - n * log(2) for k in range(n + 1)]; m = lp[max(a, b)]; return min(1., sum(exp(x) for x in lp if x <= m + 1e-9))
def pair(k, a, b): N[k + '_s'], N[k + '_l'] = int(a), int(b); N[k + '_q'] = a / max(b, 1); N[k + '_e'] = a / max(b, 1) * sqrt(1 / max(a, 1) + 1 / max(b, 1)); N[k + '_z'] = (a - b) / sqrt(max(a + b, 1))
# 1. all usable stars of the scan
A = rd('bulge_all_rates.csv.gz'); P = np.array([float(x['period_d']) for x in A]); r = np.array([float(x['rate_screen_per_yr']) for x in A]); e = np.array([float(x['error_screen']) for x in A]); sig = np.abs(r) > 5 * e
N['scanned'] = 251795; N['usable'] = len(A); C = []
for nm, lo, hi in (('short', .2, .5), ('long', .5, 1.6), ('p1', .5, .6), ('p2', .6, .85), ('p3', .85, 1.6)):
    k = (P > lo) & (P <= hi); N['n_' + nm] = int(k.sum())
    for u, v in (('1', 1e-6), ('2', 2e-6), ('3', 3e-6), ('5', 5e-6)): pair('scan_%s_%s' % (nm, u), (k & sig & (r < -v)).sum(), (k & sig & (r > v)).sum())
ed = np.array([.2, .25, .3, .35, .4, .45, .5, .55, .6, .7, .85, 1.0, 1.6]); H = np.array([[((P > a) & (P <= b) & sig & (s * r > 3e-6)).sum() for s in (-1, 1)] for a, b in zip(ed[:-1], ed[1:])])
# 2. the fast ones measured again from the raw curves
B = rd('bulge_fast_pairs.csv'); one = [x for x in B if x['confirmed_one_count'] == '1']; sh = lambda x: float(x['rate_screen_per_yr']) < 0
N['list'] = len(B); N['list_meas'] = sum(x['rate_raw_curves_per_yr'] != '' for x in B); N['conf2'] = sum(x['confirmed_two_periods'] == '1' for x in B); N['n_one'] = len(one)
for s, f in (('s', lambda x: sh(x)), ('l', lambda x: not sh(x))): q = [x for x in B if f(x) and x['rate_raw_curves_per_yr']]; N['frac_' + s] = 100 * sum(x['confirmed_two_periods'] == '1' for x in q) / len(q)
def split(k, f): pair(k, sum(sh(x) for x in one if f(x)), sum(not sh(x) for x in one if f(x)))
mI = np.median([float(x['I_mag']) for x in one]); mA = np.median([float(x['amplitude_mag']) for x in one]); N['mI'], N['mA'] = float(mI), float(mA); rr = lambda x: abs(float(x['rate_raw_curves_per_yr'])); p = lambda x: float(x['period_d'])
for k, f in (('all', lambda x: 1), ('uneq', lambda x: x['unequal_minima'] == '1'), ('alike', lambda x: x['unequal_minima'] == '0'), ('very', lambda x: x['unequal_minima'] == '1' and float(x['odd_even_ratio']) > .25), ('C', lambda x: x['type'] == 'C'), ('NC', lambda x: x['type'] == 'NC'), ('ELL', lambda x: x['type'] == 'ELL'), ('bright', lambda x: float(x['I_mag']) < mI), ('faint', lambda x: float(x['I_mag']) >= mI), ('small', lambda x: float(x['amplitude_mag']) < mA), ('large', lambda x: float(x['amplitude_mag']) >= mA), ('P1', lambda x: p(x) <= .6), ('P2', lambda x: .6 < p(x) <= .85), ('P3', lambda x: p(x) > .85), ('slow', lambda x: rr(x) < 5e-6), ('fast', lambda x: 5e-6 <= rr(x) < 1e-5), ('over5', lambda x: rr(x) >= 5e-6)): split(k, f)
N['excess_share'] = 100 * (N['all_s'] - N['all_l']) / N['all_s']
for k, a, b in (('v1', 3e-5, 9), ('v2', 1e-5, 3e-5), ('v3', 0, 1e-5)): q = [x for x in B if a <= abs(float(x['rate_screen_per_yr'])) < b]; N[k + '_n'], N[k + '_c'] = len(q), sum(x['confirmed_two_periods'] == '1' for x in q)
rad = lambda x: (15 * sum(float(v) / 60 ** i for i, v in enumerate(x['ra'].split(':'))), (-1 if x['dec'][0] == '-' else 1) * sum(abs(float(v)) / 60 ** i for i, v in enumerate(x['dec'].split(':'))))
c = np.array([rad(x) for x in B]); N['near5'] = int(sum(((np.hypot((c[:, 0] - a) * np.cos(np.radians(d)), c[:, 1] - d) * 3600 < 5).sum() - 1) for a, d in c) // 2)
# 3. random sample
S = rd('random_sample.csv')
for g, k in (('0.5-1.6', 'S1'), ('0.2-0.5', 'S0')):
    q = [x for x in S if x['period_group_d'] == g]; N[k + '_drawn'], N[k + '_usable'] = len(q), sum(x['usable'] == '1' for x in q)
    for u, v in (('2', 2e-6), ('3', 3e-6), ('5', 5e-6)): z = [float(x['rate_raw_curves_per_yr']) for x in q if x['one_count_5_sigma'] == '1']; a, b = sum(x < -v for x in z), sum(x > v for x in z); pair(k + '_' + u, a, b); N[k + '_%s_p' % u] = binom(a, b)
N['S1_ps'], N['S1_pl'] = 100 * N['S1_3_s'] / N['S1_usable'], 100 * N['S1_3_l'] / N['S1_usable']
# 4. speeding up or slowing down
G = rd('speeding_up_or_down.csv'); z = [(float(x['rate_at_mid_time_per_yr']), float(x['change_of_rate_per_yr2']) / float(x['error_of_change']), x['id'][-6:]) for x in G]; q = [x for x in z if x[0] < 0]
N['g_n'], N['g_up'], N['g_down'] = len(q), sum(x[1] < -3 for x in q), sum(x[1] > 3 for x in q)
five = ('159116', '052921', '176971', '036066', '208109'); N['five_z'] = {x[2]: x[1] for x in z if x[2] in five}; N['five_n'] = len(five)
# 5. disk
if os.path.exists(T + 'disk_fast_pairs.csv'):
    D = rd('disk_fast_pairs.csv'); c = [x for x in D if x['confirmed'] == '1']; N['disk_list'] = len(D); N['disk_meas'] = sum(x['rate_raw_curves_per_yr'] != '' for x in D); pair('disk_l1', sum(float(x['rate_screen_per_yr']) < 0 for x in D), sum(float(x['rate_screen_per_yr']) > 0 for x in D)); pair('disk', sum(float(x['rate_raw_curves_per_yr']) < 0 for x in c), sum(float(x['rate_raw_curves_per_yr']) > 0 for x in c)); N['disk_p'] = binom(N['disk_s'], N['disk_l'])
    k = json.load(open(R + '/tables/disk_counts.json')); N.update({'disk_' + a: b for a, b in k.items()}); pair('diskshort', k['short_s'], k['short_l'])
# 6. the gas needed: P'/P = 3 (M'/M1) (1 - M1/M2)... for a steady flow without losses from the heavier star M1 to the lighter one M2
M1, M2, L, Rs = 2.0, 1.0, 15., 2.0; N['mdot'] = 3e-6 / (3 * (1 / M2 - 1 / M1)); N['tkh'] = 3.1e7 * M1 ** 2 / (Rs * L); N['mth'] = M1 / N['tkh']
json.dump(N, open(R + '/numbers.json', 'w'), indent=1)
for k in ('all', 'uneq', 'alike', 'very', 'C', 'NC', 'ELL', 'bright', 'faint', 'small', 'large', 'P1', 'P2', 'P3', 'slow', 'fast', 'over5', 'scan_long_3', 'scan_short_3', 'scan_long_1', 'S1_3', 'S0_3', 'disk', 'diskshort'): print('%-12s %s : %s = %.1f +- %.1f' % (k, N.get(k + '_s'), N.get(k + '_l'), N.get(k + '_q', 0), N.get(k + '_e', 0)))
print({k: v for k, v in N.items() if not k.endswith(('_s', '_l', '_q', '_e', '_z'))})
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2)); a = ax[0]; w = np.diff(ed); x = ed[:-1]; a.stairs(H[:, 0] / w / 1000, ed, color='C3', lw=1.8, label='shrinking'); a.stairs(H[:, 1] / w / 1000, ed, color='C0', lw=1.8, ls='--', label='lengthening'); a.axvline(.5, c='grey', lw=.7); a.set_xscale('log'); a.set_yscale('log'); a.set_xticks([.2, .3, .5, 1, 1.6], ['0.2', '0.3', '0.5', '1', '1.6']); a.minorticks_off(); a.set_xlabel('orbital period (d)'); a.set_ylabel('thousand stars per day of period'); a.legend(fontsize=9); a.set_title('(a) faster than 3 in a million per year, all stars', fontsize=10)
a = ax[1]; v = np.array([float(x['rate_raw_curves_per_yr']) for x in one]) * 1e6; b = np.arange(2.5, 12.1, .5); a.hist(-v[v < 0], b, histtype='step', color='C3', lw=1.8, label='shrinking, %d' % N['all_s']); a.hist(v[v > 0], b, histtype='step', color='C0', lw=1.8, ls='--', label='lengthening, %d' % N['all_l']); a.set_yscale('log'); a.set_xlabel('rate, millionths of the period per year'); a.set_ylabel('stars'); a.legend(fontsize=9); a.set_title('(b) 0.5 to 1.6 d, confirmed on the raw curves', fontsize=10)
a = ax[2]; L = [('all', 'all'), ('unequal eclipses', 'uneq'), ('alike eclipses', 'alike'), ('type NC', 'NC'), ('type ELL', 'ELL'), ('type C', 'C'), ('0.50-0.60 d', 'P1'), ('0.60-0.85 d', 'P2'), ('0.85-1.60 d', 'P3'), ('brighter half', 'bright'), ('fainter half', 'faint'), ('random sample', 'S1_3'), ('control 0.2-0.5 d', 'scan_short_3')]
if 'disk_s' in N and N['disk_s']: L.insert(12, ('Galactic disk', 'disk'))
for i, (t, k) in enumerate(L): a.errorbar(N[k + '_q'], -i, xerr=N[k + '_e'], fmt='ko' if k != 'scan_short_3' else 'gs', ms=5)
a.axvline(1, c='grey', lw=.7); a.set_yticks([-i for i in range(len(L))], [t for t, _ in L], fontsize=8); a.set_xlabel('shrinking stars for each lengthening star'); a.set_title('(c) the ratio in parts of the sample', fontsize=10); plt.tight_layout(); plt.savefig(R + '/figure.pdf'); plt.savefig(R + '/figure.png', dpi=110)
