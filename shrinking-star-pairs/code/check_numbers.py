"""Every number in the paper must come from numbers.json (through numbers.tex) or from data/quoted_numbers.csv.
Usage: python3 check_numbers.py   (after analyse.py and make_paper.py)"""
import os, re, json, math, subprocess, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); old = open(R + '/numbers.tex').read(); subprocess.run([sys.executable, os.path.join(R, 'code', 'make_paper.py')], check=True, stdout=subprocess.DEVNULL); assert open(R + '/numbers.tex').read() == old, 'numbers.tex was not made from numbers.json'
M = dict(re.findall(r'\\newcommand\{\\(\w+)\}\{(.*)\}', old)); t = open(R + '/paper.tex').read(); t = t[t.index(r'\begin{abstract}'):t.index(r'\section*{Data and code}')]; used = set()
def sub(m):
    if m[1] in M: used.add(m[1]); return ' '
    return m[0]
body = re.sub(r'\\([A-Za-z]+)(?:\{\})?', sub, t)                       # measured numbers out
body = re.sub(r'\\(?:cite\w*|ref|label|includegraphics|begin|end|rawinput)(?:\[[^\]]*\])*\{[^}]*\}', ' ', body); body = body.replace(r'\hspace{2em}', ''); body = re.sub(r'c@\{[^}]*\}', '', body); body = re.sub(r'M_[12]', ' ', body); body = body.replace('OGLE-III', '').replace('-3\\,|', ' 3 ').replace('Gaia DR4', '').replace(r'\chi^2', '').replace('Figure 2', '').replace('$-$', ' ').replace(r'\,', ''); body = re.sub(r'\\ee\{-?\d+\}|width=\S+|\\setlength\S+', ' ', body)
Q = {l.split(';')[0] for l in open(R + '/data/quoted_numbers.csv').read().split('\n')[1:] if l}; bad = []; ok = 0
for x in re.findall(r'[-]?\d+(?:\.\d+)?', body):
    if x in Q or x.lstrip('-') in Q: ok += 1
    else: bad.append(x)
print('measured numbers used in the text: %d of %d in numbers.tex; quoted numbers: %d; without a source: %s' % (len(used), len(M), ok, bad))
# counts made again here from the tables with plain Python, not with analyse.py
import csv, gzip
N = json.load(open(R + '/numbers.json')); T = R + '/tables/'; B = list(csv.DictReader(open(T + 'bulge_fast_pairs.csv'))); S = list(csv.DictReader(open(T + 'random_sample.csv'))); D = list(csv.DictReader(open(T + 'disk_fast_pairs.csv'))); f = lambda x, k: float(x[k]); c = {}
one = [x for x in B if x['confirmed_one_count'] == '1']; c['all'] = [sum(s * f(x, 'rate_raw_curves_per_yr') > 0 for x in one) for s in (-1, 1)]
c['uneq'] = [sum(s * f(x, 'rate_raw_curves_per_yr') > 0 and x['unequal_minima'] == '1' for x in one) for s in (-1, 1)]; c['NC'] = [sum(s * f(x, 'rate_raw_curves_per_yr') > 0 and x['type'] == 'NC' for x in one) for s in (-1, 1)]
c['S1_3'] = [sum(s * f(x, 'rate_raw_curves_per_yr') > 3e-6 for x in S if x['period_group_d'] == '0.5-1.6' and x['one_count_5_sigma'] == '1') for s in (-1, 1)]; c['disk'] = [sum(s * f(x, 'rate_raw_curves_per_yr') > 0 for x in D if x['confirmed'] == '1') for s in (-1, 1)]
q = {'scan_long_3': [0, 0], 'scan_short_3': [0, 0], 'scan_long_1': [0, 0]}
for x in csv.DictReader(gzip.open(T + 'bulge_all_rates.csv.gz', 'rt')):
    p, r, e = f(x, 'period_d'), f(x, 'rate_screen_per_yr'), f(x, 'error_screen')
    if abs(r) <= 5 * e: continue
    k = 'short' if .2 < p <= .5 else 'long' if .5 < p <= 1.6 else ''
    for n, v in (('3', 3e-6), ('1', 1e-6)):
        if k and 'scan_%s_%s' % (k, n) in q and abs(r) > v: q['scan_%s_%s' % (k, n)][r > 0] += 1
c.update(q)
for k, (a, b) in c.items():
    good = a == N[k + '_s'] and b == N[k + '_l']; print('%-13s counted again %d : %d, paper %d : %d %s' % (k, a, b, N[k + '_s'], N[k + '_l'], 'ok' if good else 'DIFFERENT')); bad += [] if good else [k]
# the splits at the medians, and at the rounded limits that version 1 printed
def halves(key, lim): return [sum((f(x, key) < lim) == low and s * f(x, 'rate_raw_curves_per_yr') > 0 for x in one) for low in (True, False) for s in (-1, 1)]
v = [halves('I_mag', N['mI']), halves('amplitude_mag', N['mA']), halves('I_mag', 17.6), halves('amplitude_mag', .21), sum((f(x, 'I_mag') < N['mI']) == (f(x, 'amplitude_mag') < N['mA']) for x in one), len(one)]
good = v == [[N[k] for k in ('bright_s', 'bright_l', 'faint_s', 'faint_l')], [N[k] for k in ('small_s', 'small_l', 'large_s', 'large_l')], [425, 129, 368, 155], [418, 125, 375, 159], 613, 1077]; print('splits by brightness and amplitude', v, 'ok' if good else 'DIFFERENT'); bad += [] if good else ['splits']
print('ALL OK' if not bad else 'NOT OK'); sys.exit(bool(bad))
