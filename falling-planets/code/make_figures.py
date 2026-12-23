"""Figures 1 and 2 and the two tables of the paper, from the files in ../data.   python3 make_figures.py FOLDER"""
import csv, os, sys
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', ''); O = sys.argv[1] if len(sys.argv) > 1 else '.'
R = lambda n: list(csv.DictReader(open(D + n))); res = R('results.csv'); pl = {p['object']: p for p in R('planets.csv')}
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'stix'})
S = [r for r in res if r['in_sample'] == '1']; S.sort(key=lambda r: -float(r['strength'])); f, a = plt.subplots(figsize=(6.6, 3.5)); y = np.arange(len(S))[::-1]
for r, q in zip(S, y):
    n = r['object']; c = '#b2182b' if n == 'WASP-12 b' else '#b8860b' if n == 'WASP-4 b' else '#2166ac'
    a.errorbar(float(r['strength']), q, xerr=float(r['strength_err']), fmt='s' if n == 'KELT-1 b' else 'o', color=c, ms=4.5, capsize=2, lw=1.2)
a.axvline(1, color='#b2182b', lw=.8, ls='--'); a.axvline(0, color='k', lw=.8); a.axvline(.5, color='grey', lw=.8, ls=':'); a.set_yticks(y); a.set_yticklabels([r['object'].replace('-', '\u2212' if False else '-') for r in S]); a.set_xlim(-.9, 3.05); a.set_xlabel('strength of the pull (0: orbit constant, 1: as strong as WASP-12)')
a.text(2.42, y[0] - .95, 'velocities point to a\ncompanion, not a tide', color='#b8860b', ha='center', va='top', fontsize=8); f.tight_layout(); f.savefig(O + '/fig_strength.pdf'); plt.close(f)
d = R('wasp4_difference.csv'); g = lambda k: np.array([float(x[k]) for x in d]); t = g('year'); D1 = g('companion_minus_decay_s'); e = np.hypot(g('error_decay_s'), g('error_companion_s')); m = t <= 2031.8; assert len(t) > 100
f, a = plt.subplots(figsize=(6.6, 2.9)); a.fill_between(t[m], (D1 - e)[m], (D1 + e)[m], color='#2166ac', alpha=.2, lw=0, label='combined error of the two predictions'); a.plot(t[m], D1[m], color='#2166ac', lw=1.5, label='companion (cubic velocity) minus decay'); a.plot(t[m], g('circular_minus_decay_s')[m], color='#b8860b', lw=1.3, ls='--', label='companion on a circle minus decay')
a.axhline(0, color='k', lw=.7); a.axvspan(2026.1, 2026.45, color='grey', alpha=.35, lw=0); a.text(2025.9, 118, 'TESS\nsectors\n2026', ha='right', fontsize=8, color='#444444')
a.errorbar([2009.3], [60], yerr=[9], color='k', capsize=2, lw=1); a.text(2009.7, 60, 'error of one TESS sector', va='center', fontsize=8)
a.set_xlabel('year'); a.set_ylabel('difference in transit time (s)'); a.legend(fontsize=8, loc='upper left', bbox_to_anchor=(0.01, 1.0), frameon=False); a.set_xlim(2007.5, 2031.8); a.set_ylim(-45, 215); f.tight_layout(); f.savefig(O + '/fig_wasp4.pdf'); plt.close(f)
num = lambda x, k: ('$%.*f$' % (k, float(x))).replace('$-0.000$', '$0.000$'); tab = []
def dec(e): return 3 if e < .01 else 2
for r in res:
    p = pl[r['object']]; e = float(r['strength_err']); k = dec(e); u, l = float(p['a_over_rstar_err_plus']), float(p['a_over_rstar_err_minus']); q = 3 if 0 < u < .1 else 2
    ea = '%.2f$^b$' % float(p['a_over_rstar']) if u == 0 else ('$%.*f\\pm%.*f$' % (q, float(p['a_over_rstar']), q, u) if u == l else '$%.*f^{+%.*f}_{-%.*f}$' % (q, float(p['a_over_rstar']), q, u, q, l))
    tab.append((r['in_sample'], ' & '.join([r['object'] + ('$^a$' if r['object'] == 'KELT-1 b' else ''), r['n_times'], '%.0f--%.0f' % (np.floor(float(r['first_year'])), np.floor(float(r['last_year']))), ea, num(r['dpdt_expected'], 1), '$%.2f\\pm%.2f$' % (float(r['dpdt']), float(r['dpdt_err'])), '$%.2f\\pm%.2f$' % (float(r['dpdt_first_program']), float(r['dpdt_first_program_err'])), '$%.*f\\pm%.*f$' % (k, float(r['strength']), k, e), '%.2f' % float(r['life_at_wasp12_strength_myr'])]) + r' \\'))
open(O + '/tab_strength.tex', 'w').write('\n'.join(x for i, x in tab if i == '1') + '\n\\midrule\n' + '\n'.join(x for i, x in tab if i == '0') + '\n')
open(O + '/tab_wasp4.tex', 'w').write('\n'.join(' & '.join([r['utc_at_la_silla'], r['epoch'], r['bjd_tdb_decay'], '%s (%s)' % (r['error_decay_s'], r['error_decay_uncorrelated_s']), r['bjd_tdb_companion'], r['error_companion_s'], r['companion_minus_decay_s'], r['circular_minus_decay_s']]) + r' \\' for r in R('wasp4_predictions.csv')) + '\n')
src = sorted({r['references'].split(',')[-1].strip() for r in R('transit_times.csv') if r['references'] and r['used'] == '1'}); oth = sorted({q.strip() for r in R('transit_times.csv') if r['used'] == '1' for q in r['references'].split(',')[:-1]} - set(src))
esc = lambda s: s.replace('&', r'\&'); open(O + '/sources.tex', 'w').write(', '.join(esc(s) for s in src) + '.' + ((' Collected again or measured again in: ' + ', '.join(esc(s) for s in oth) + '.') if oth else '')); print('sources', len(src), len(oth), src[:3])
