"""Checks every number in the text of the paper. usage: python check_numbers.py   (seconds)
1. Every number that comes from our data is filled in again from ../results and ../data and compared with tex/paper.tex.
2. Every other number in the text must be listed, with its source, in ../tables/numbers_from_elsewhere.csv.
3. Some values are computed afresh from the star data, without the result files."""
import sys, os, re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paper_values import *; from make_paper import render
T = os.path.join(HERE, '..', 'tex', ''); t = open(T+'paper_template.tex').read(); p = open(T+'paper.tex').read(); V = values(); bad = 0
for i, (x, y) in enumerate(zip(render(t, V).split('\n'), p.split('\n')), 1):
    if x != y: bad += 1; print('line', i, 'differs:\n   files:', x[:200], '\n   paper:', y[:200])
if len(render(t, V).split('\n')) != len(p.split('\n')): bad += 1; print('the paper has a different number of lines')
print('1. %d numbers filled in from the files, %d lines differ' % (t.count('<<'), bad))
body = t[t.index('\\begin{abstract}'):t.index('\\begin{thebibliography}')]; body = full = re.sub(r'<<[^>]*>>', ' ', body)
for r in sorted(csv.DictReader(open(os.path.join(HERE, '..', 'tables', 'numbers_from_elsewhere.csv'))), key=lambda r: -len(r['text'])):
    if r['text'] not in full: bad += 1; print('listed but not in the paper:', r['text'])
    if '=' in r['value_key']:                                 # a rounded number of ours, written out in words or by hand
        k, lo, hi = re.match(r'(.*)=(.*)\.\.(.*)', r['value_key']).groups()
        if not float(lo) <= V[k] <= float(hi): bad += 1; print('rounded number does not fit:', r['text'], k, V[k])
    body = body.replace(r['text'], ' ')
body = re.sub(r'\\(cite\w*|ref|label|includegraphics|url|href|begin|end|cmidrule|multicolumn|parbox|hspace|citealt)(\([a-z]+\))?(\[[^\]]*\])?(\{[^{}]*\})+', ' ', body); body = re.sub(r'\\setlength\{[^}]*\}\{[^}]*\}|\\\\\[[^\]]*\]|p\{[^}]*\}|@\{[^}]*\}|\*\{\d\}', ' ', body)
body = re.sub(r'\\chi\^2|program [12]|star [12]\b|s\$\^\{-1\}\$|2MASS|W1|\^\{\\rm a\}', ' ', body)      # signs and names
left = [body[max(0, m.start()-35):m.end()+25].replace('\n', ' ') for m in re.finditer(r'\d[\d.,]*', body)]; bad += len(left)
print('2. numbers without a source: %d' % len(left)); [print('   ...', x) for x in left]
print('3. computed afresh')
def test(name, got, want, tol):
    global bad; ok = abs(got-want) <= tol; bad += not ok; print('   %-66s %10.4f  paper %10.4f  %s' % (name, got, want, 'ok' if ok else 'WRONG'))
for k, s in (('a', S1), ('b', S2)):
    d, r = positions(s), velocities(s); q = result('fit_%s.json' % s)['best']['p']; D = np.c_[base(d), orb(d, *q[:3]), orb(d, *q[3:])]; a, x = wls(D, d['w'], d['s']); c, h = rvb(r['t'], *q[:3]); b, y = wls(np.array([np.ones_like(c), c, h]).T, r['v'], r['e']); z = derive(np.array(q), a, b, HOST[s][0])
    test(s+' chi2 of the positions', x, V[k+'.chi_pos'], .01); test(s+' chi2 of the velocities', y, V[k+'.chi_rv'], .01); test(s+' mass at the best fit (Jupiter masses)', z['m3'], V[k+'.m3'], .01); test(s+' chi2 without the outer orbit', wls(D[:, :9], d['w'], d['s'])[1], V[k+'.al.degree1.chi2_before'], .5)
    test(s+' G from the mean flux with the DR4 zero point 25.6237', V[k+'.br.G_from_flux'], V[k+'.g.gaia_source.phot_g_mean_mag'], .001)
test('mass of the outer body around one star (Gaia: nss_masses)', V['a.g.mJ_again'], V['a.g.mJ'], .3)
print('RESULT', 'every number checked, nothing wrong' if not bad else '%d problems' % bad); sys.exit(bool(bad))
