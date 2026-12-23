"""Checks every number in the text of the paper against the files in ../data.
python3 check_paper.py ../paper/paper.tex        prints the numbers that do not agree and the digits that nobody vouches for; both lists must be empty
In the text a number from our files is written \\val{file/key}{number}, a number from another paper \\lit{key}{number} (data/literature_values.csv)."""
import csv, json, os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, '..', 'data', ''); sys.path.insert(0, H); sys.dont_write_bytecode = True; import fit_periods as F
R = lambda n: list(csv.DictReader(open(D + n))); num = json.load(open(D + 'numbers.json')); w4 = json.load(open(D + 'wasp4_numbers.json')); res = {r['object']: r for r in R('results.csv')}; pl = {r['object']: r for r in R('planets.csv')}; pred = {r['year']: r for r in R('wasp4_predictions.csv')}; lit = {r['key']: r['value'] for r in R('literature_values.csv')}
T = R('transit_times.csv'); S = [r for r in res.values() if r['in_sample'] == '1']; rest = [r for r in S if r['object'] not in ('WASP-12 b', 'WASP-4 b')]; inj = R('injection_test.csv'); tr = [r['outcome'] for r in R('traced_times.csv')]; cut = [r for r in R('sample_cuts.csv') if r['shape'] == 'published']; f = lambda o, k: float(res[o][k]); num['n13'] = len(S)
# the times of WASP-43 b that were left out: their mean distance from the fit to the others
A = [r for r in T if r['object'] == 'WASP-43 b']; g = lambda Q, k: np.array([float(r[k]) for r in Q]); U = [r for r in A if r['used'] == '1']; V = [r for r in A if r['used'] == '0']
E, t = g(U, 'epoch'), g(U, 'bjd_tdb'); c = np.polyfit(E, t - t.mean(), 2, w=1 / np.hypot(g(U, 'error_used_s'), 20)); d = (g(V, 'bjd_tdb') - t.mean() - np.polyval(c, g(V, 'epoch'))) * 86400; w = g(V, 'error_used_s')**-2.; off = (d * w).sum() / w.sum(); oe = max(1 / np.sqrt(w.sum()), d.std(ddof=1) / np.sqrt(len(d)))
yes = [abs(float(r['injected_strength'])) for r in inj if abs(float(r['injected_strength'])) > .3]
calc = dict(n_planets=sum(pl[r['object']]['type'] == 'planet' for r in S), n10=len(S) - 3, w4_max2026=max(abs(w4['difference_s_sector_%d' % s]) for s in (103, 105, 106)), n_candidates=len(R('candidates.csv')), n_sectors=sum(r['kind'] == 'TESS' for r in T), w43_n=len(V), w43_off=-off, w43_err=oe, ndraw=F.NDRAW, p_used=100 * num['p_rest_used'],
    max_prog=max(abs(float(r['dpdt']) - float(r['dpdt_first_program'])) / float(r['dpdt_err']) for r in S), inj_n=len(inj) if all(r['correct'] == '1' for r in inj) else -1, inj_yes=len(yes), inj_lo=min(yes), inj_hi=max(yes), tr_n=len(tr), tr_src=sum('measured it' in o for o in tr), tr_oth=sum('later' in o for o in tr), tr_utc=sum('UTC' in o for o in tr),
    ch_k16=100 * f('KELT-16 b', 'chance_above_half'), ch_k9=100 * f('KELT-9 b', 'chance_above_half'), ch_w103=100 * f('WASP-103 b', 'chance_above_half'), gr_strength=float(lit['gr_p']) / f('TOI-2109 b', 'dpdt_expected'), h18=f('HATS-18 b', 'dpdt') / f('HATS-18 b', 'dpdt_err'), cut_lo=min(float(r['largest_strength_error']) for r in cut), cut_hi=max(float(r['largest_strength_error']) for r in cut), cut_nmin=min(int(r['n_objects']) for r in cut), cut_nmax=max(int(r['n_objects']) for r in cut),
    w33_err=f('WASP-33 b', 'strength_err') * float(pl['WASP-33 b']['mass_jup']) / float(lit['ad_w33']), rate12=num['rate'] * 1e12, ratehigh12=num['rate_high'] * 1e12, s103=103, s105=105, s106=106, last_sector=max(int(r['source'].split()[2].strip(',')) for r in T if r['kind'] == 'TESS'), n_single=len(R('single_transits.csv')),
    n_rows=len(res), v1_life=num['life_myr'] * 2 / 3, v1_breakup=num['life_breakup_myr'] * 2 / 3, v1_rate12=num['rate'] * 1.5e12, v1_ratehigh12=num['rate_high'] * 1.5e12, **{'v1_left_' + o: f(o, 'life_at_wasp12_strength_myr') * 2 / 3 for o in ('WASP-12 b', 'TOI-2109 b', 'KELT-1 b', 'WASP-18 b')})   # version 1 used 2/13 instead of 3/13
def value(p):
    k = p.split('/')
    if k[0] in ('num', 'w4'):
        v = num if k[0] == 'num' else w4
        for q in k[1:]: v = v[int(q)] if isinstance(v, list) else v[q]
        return float(v)
    if k[0] == 'res': return f(k[1], k[2]) * (-1 if k[-1] == 'neg' else 1)
    if k[0] == 'pl': return float(pl[k[1]][k[2]])
    if k[0] == 'pred': return float(pred[k[1]][k[2]])
    return float(calc[k[1]])
x = open(sys.argv[1]).read(); x = x[x.index(r'\begin{document}'):]; bib = x.index(r'\begin{thebibliography}'); x = x[:bib]; bad = []; n = 0
def v(m):
    global n; n += 1; s = m[2].replace(r'\,', ''); q = len(s.split('.')[1]) if '.' in s else 0; a = value(m[1])
    if abs(a - float(s)) > .5 * 10**-q * 1.0001 + 1e-9: bad.append((m[1], m[2], a))
    return ' '
def l(m):
    global n; n += 1
    if m[1] not in lit or float(lit[m[1]]) != float(m[2]): bad.append((m[1], m[2], lit.get(m[1])))
    return ' '
x = re.sub(r'\\val\{([^{}]*)\}\{([^{}]*)\}', v, x); x = re.sub(r'\\lit\{([^{}]*)\}\{([^{}]*)\}', l, x)
# statements in words
half = {r['object'] for r in rest if float(r['sigma_below_half']) < 3}; ok = [('five objects not excluded at half strength', half == {'KELT-16 b', 'KELT-9 b', 'WASP-103 b', 'WASP-33 b', 'HAT-P-23 b'}), ('last two below one per cent', max(f(o, 'chance_above_half') for o in ('WASP-33 b', 'HAT-P-23 b')) < .01), ('own distances change no verdict', all(float(r['sigma_below_full_own_shape']) > 3 and float(r['strength_own_shape']) < .5 for r in rest) and all(f(o, 'strength_own_shape') > .5 for o in ('WASP-12 b', 'WASP-4 b'))),
    ('only WASP-12 b and WASP-4 b are strong in every cut', all(set(r['strong_and_sure'].split('; ')) <= {'WASP-12 b', 'WASP-4 b'} and 'WASP-12 b' in r['strong_and_sure'] for r in R('sample_cuts.csv'))), ('at 1/3 WASP-103 b out, WASP-87 b in', [('WASP-103' not in r['objects'] and 'WASP-87' in r['objects'] and r['n_objects'] == '13') for r in cut if r['largest_strength_error'] == '0.333'] == [True]), ('six objects in the blind test', len({r['object'] for r in inj}) == 6), ('last sector lies in mid-2026', 2461222.5 < max(float(r['bjd_tdb']) for r in T) < 2461253.5), ('formal error of KELT-1 b', res['KELT-1 b']['dpdt_err_resampled'] == ''), ('largest growth is HATS-18 b', max(S, key=lambda r: float(r['dpdt']) / float(r['dpdt_err']))['object'] == 'HATS-18 b'), ('KELT-16 b is the weakest exclusion', min(rest, key=lambda r: float(r['sigma_below_full']))['object'] == 'KELT-16 b')]
bad += [('statement', a, 'not true') for a, b in ok if not b]
# what is left: names, labels, links, dates and fixed words that carry digits
for q in (r'\\(?:cite[tp]?|ref|label|eqref|rawinput|url)\{[^}]*\}', r'\\href\{[^}]*\}\{[^}]*\}', r'\\includegraphics\[[^]]*\]\{[^}]*\}', r'\\(?:begin|end)\{[^}]*\}(?:\[t\])?(?:\{l[lrc]*\})?(?:\{2\})?', r'\\setlength\{[^}]*\}\{[^}]*\}', r'\\parbox\{[^}]*\}', r'\\\\\[3pt\]', r'(?:WASP|KELT|HATS|HAT-P|TOI|TrES)-\d+', r'2021AJ\.\.\.\.162\.\.\.18S', r'J/A\+A/657/A52', r'NAS 5--26555', r'BJD', r'10\^\{?-?\d+\}?', r'DR3', r'yr\$?\^\{-1\}', r'\^\{-1\}', r'95\\%', r'2-minute', r'strength[s]?\W*(?:1|0)\b', r'Strength 1', r'\$?G=12\$?', r'\\tfrac\{[23]\}\{13\}', r'P\^\{-10/3\}', r'[Vv]ersion [12]\b', r'factor of 1\.5', r'5000 to 7000~K', r'0\.8 to 2\.5 solar', r'\b1/3\b', r'below 1\.3', r'\b(?:1|2) of ', r'equation~3', r'E\^2', r'\\frac12', r'\\chi\^2', r'2\\,Q', r'\b20(?:2[0-9]|3[01])\b', r'dP|dt', r'T_0', r'\\arraystretch\}\{1\.\d+\}'): x = re.sub(q, ' ', x)
left = [(m[0], x[max(0, m.start() - 40):m.end() + 25].replace('\n', ' ')) for m in re.finditer(r'\d[\d.]*', x)]
print('numbers checked:', n, '| statements checked:', len(ok)); print('do not agree:', bad); print('not vouched for:', left); sys.exit(bool(bad or left))
