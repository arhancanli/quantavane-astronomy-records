"""Checks the numbers in the text of the paper.   python3 check_paper.py ../paper/paper.tex
\\val{key}{number} is compared with ../data/numbers.json (rounded to the digits printed), \\lit{key}{number} with ../data/literature_values.csv, \\nm{...} marks names, dates, identifiers and round limits; these are not checked (add -v to list them).
Digits that stand outside these marks are printed. Both lists must be empty. A few statements in words are tested as well."""
import csv, json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, '..', 'data', ''); N = json.load(open(D + 'numbers.json')); L = {r['key']: float(r['value']) for r in csv.DictReader(open(D + 'literature_values.csv'))}; R = lambda n: list(csv.DictReader(open(D + n)))
x = open(sys.argv[1]).read(); x = x[x.index(r'\begin{document}'):x.index(r'{\small\paragraph{References.}')]; bad = []; used = set(); n = 0
def val(k):
    v = N
    for q in k.split('/'): v = v[q]
    return float(v)
def near(a, s):
    q = len(s.split('.')[1]) if '.' in s else 0; return abs(a - float(s)) <= .5 * 10**-q * 1.001 + 1e-9
def fv(m):
    global n; n += 1
    try: a = val(m[1])
    except Exception: bad.append((m[1], m[2], 'no such number')); return ' '
    if not near(a, m[2]): bad.append((m[1], m[2], a))
    return ' '
def fl(m):
    global n; n += 1; used.add(m[1])
    if m[1] not in L or not near(L[m[1]], m[2]): bad.append((m[1], m[2], L.get(m[1])))
    return ' '
x = re.sub(r'\\val\{([^{}]*)\}\{([^{}]*)\}', fv, x); x = re.sub(r'\\lit\{([^{}]*)\}\{([^{}]*)\}', fl, x); by_hand = sorted({m for m in re.findall(r'\\nm\{([^{}]*)\}', x) if re.search(r'\d', m)}); x = re.sub(r'\\nm\{[^{}]*\}', ' ', x)
x = re.sub(r'\\(includegraphics\[[^\]]*\]\{[^}]*\}|vspace\{[^}]*\}|url\{[^}]*\}|begin\{tabular\}\{(?:[^{}]|\{[^{}]*\})*\}|section\*\{\d\.)', ' ', x); x = x.replace('AU$^2$', '').replace(r'arhan@quantavane.com', '')
left = [(m[0], x[max(0, m.start() - 40):m.end() + 20].replace('\n', ' ')) for m in re.finditer(r'\d[\d.,]*', x)]
ir = R('infrared_halfyear.csv'); bt = R('blind_test.csv'); a = {(r['star'], round(float(r['year']), 1)): r for r in ir if r['program'] == 'first'}; b = {(r['star'], round(float(r['year']), 1)): r for r in ir if r['program'] == 'second'}
both = [abs(float(a[k][c]) - float(b[k][c])) for k in a if k in b for c in ('W1_mag', 'W2_mag') if b[k][c] and a[k][c]]; J = N['J195819']; S = N['J085453']
du = [(float(r['T_high_K']) - float(r['T_low_K'])) / 2 for r in R('dust_by_visit.csv') if r['star'] == 'J195819' and '2020' <= r['year'][:4] <= '2022']
ok = [('errors of the temperature 2020 to 2022', 115 < min(du) < 125 and 215 < max(du) < 225), ('a rise of 10 per cent is almost never found', all(int(r['n_found']) <= 2 for r in R('injection_test.csv') if r['rise_pct'] == '10')), ('second maximum in 2019.79', max((v['W2'], k) for k, v in J.items() if k[:5] in ('v2019', 'v2020', 'v2021'))[1] == 'v2019.79'), ('the two programs agree in every half-year to 0.05 mag', max(both) < .05), ('all claims and ASASSN-21qj are a sudden rise', all(r['lc_verdict'] == 'RISE ON STAR' for r in bt if r['kind'] == 'claim' or r['name'] == 'ASASSN21qj')), ('one neighbour trap passed the light curve', sum(r['lc_verdict'] == 'RISE ON STAR' for r in bt if r['kind'] == 'neighbour') == 1), ('no shuffled curve passed', not any(r['lc_verdict'] == 'RISE ON STAR' for r in bt if r['kind'] == 'shuffled')), ('one variable passed', sum(r['lc_verdict'] == 'RISE ON STAR' for r in bt if r['kind'] == 'variable') == 1),
      ('visible light highest in 2019', max((r for r in R('asassn_halfyear.csv') if r['star'] == 'J195819' and r['band'] == 'V and g tied'), key=lambda r: float(r['change_pct']))['year'][:4] == '2019'), ('ten-day low no deeper than in quiet stars', S['asas']['tenday_lowest'] > S['asas']['quiet_tenday_lowest']), ('dust temperature range of the first star', all(S['v2020.91']['T'] <= S[k]['T'] <= S['v2024.34']['T'] for k in S if k[:2] == 'v2')), ('2020 to 2022 range of the second star', all(J['v2020.34']['T'] <= J[k]['T'] <= J['v2021.79']['T'] for k in J if k[:5] in ('v2020', 'v2021', 'v2022')))]
bad += [('statement', t, 'not true') for t, v in ok if not v]; print('numbers checked', n, '| largest difference between the programs %.3f mag' % max(both), '| statements', len(ok)); print('WRONG', len(bad)); [print('  ', b_) for b_ in bad]; print('NOT VOUCHED FOR', len(left)); [print('  ', l) for l in left]; print('unused literature values', sorted(set(L) - used))
if '-v' in sys.argv: print('names, dates and limits marked by hand, not checked:', by_hand)
