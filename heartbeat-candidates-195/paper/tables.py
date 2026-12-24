"""Tables 2 and 3 of the paper, made from candidates_195.csv. Run: python paper/tables.py"""
import csv, os
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'; A = list(csv.DictReader(open(R + 'candidates_195.csv', newline=''))); f = float
P = sorted([r for r in A if r['status'] == 'new' and not r['kadlec_2026'] and r['tide_shown_by_both'] == 'yes' and r['strength'] == 'plain'], key=lambda r: -f(r['pulse_peak_to_peak_ppm']))[:12]
open(R + 'paper/tab_twelve.tex', 'w').write('\n'.join(f"{r['tic']} & {r['gaia_dr4']} & {f(r['G']):.2f} & {f(r['period_d']):.4f} & {f(r['ecc']):.3f} & {f(r['t_closest_btjd']):.2f} & {f(r['pulse_peak_to_peak_ppm']) / 1e3:.1f} & {f(r['strength_z']):.1f}\\\\" for r in P) + '\n')
def src(r):
    if r['heartbeat_source'].startswith('Uronen'): return 0, 'published heartbeat star, Uronen et al. (2024)'
    if 'Flanagan' in r['heartbeat_source']: return 1, 'candidate, Flanagan (2026b)' + ('; Kadlec: ambiguous' if 'ambiguous' in r['kadlec_2026'] else '')
    if r['heartbeat_source']: return (2 if 'confirmed' in r['kadlec_2026'] else 3), 'candidate, Kadlec (2026)' + (', confirmed there in two sectors' if 'confirmed' in r['kadlec_2026'] else '') + ('; K2 notes of 2016' if '2016' in r['heartbeat_source'] else '')
    if r['kadlec_2026']: return (4 if 'ambig' in r['kadlec_2026'] else 5), 'Kadlec (2026): ' + ('ambiguous' if 'ambig' in r['kadlec_2026'] else 'rejected, edge or gap in the data')
L = sorted([(src(r), int(r['tic']), r) for r in A if src(r)], key=lambda x: x[:2])
esc = lambda t: ' '.join(t.split()).replace('_', '\\_') or '--'
o = []; last = None
for (k, t), n, r in L:
    if last is not None and (k > 3) != (last > 3): o.append('\\midrule')
    last = k; o.append(f"{n} & {esc(r['name'])} & {t} & {r['tide_shown_by_both']}\\\\")
open(R + 'paper/tab_listed.tex', 'w').write('\n'.join(o) + '\n'); print('RESULT tables', len(P), len(L))
