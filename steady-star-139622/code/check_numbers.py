"""Every number in the paper must come from numbers.json (through numbers.tex), from the season table, or from data/quoted_numbers.csv.
Usage: python3 check_numbers.py   (after measure.py and make_paper.py)"""
import os, re, json, math, subprocess, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); old = open(R + '/numbers.tex').read(); subprocess.run([sys.executable, os.path.join(R, 'code', 'make_paper.py')], check=True, stdout=subprocess.DEVNULL); assert open(R + '/numbers.tex').read() == old, 'numbers.tex was not made from numbers.json'
M = dict(re.findall(r'\\newcommand\{\\(\w+)\}\{(.*)\}', old)); t = open(R + '/paper.tex').read(); t = t[t.index(r'\begin{abstract}'):t.index(r'\section*{Data and code}')]; used = set()
def sub(m):
    if m[1] in M: used.add(m[1]); return ' '
    return m[0]
body = re.sub(r'\\([A-Za-z]+)(?:\{\})?', sub, t)                       # measured numbers out
body = re.sub(r'\\(?:cite\w*|ref|label|includegraphics|begin|end|rawinput)(?:\[[^\]]*\])*\{[^}]*\}', ' ', body); body = body.replace('OGLE-III', '').replace('Gaia DR4', '').replace(r'\chi^2', '').replace('Figure 2', '').replace('$-$', ' ').replace(r'\,', ''); body = re.sub(r'\\ee\{-?\d+\}|width=\S+|\\setlength\S+', ' ', body)
Q = {l.split(';')[0] for l in open(R + '/data/quoted_numbers.csv').read().split('\n')[1:] if l}; bad = []; ok = 0
for x in re.findall(r'\d+:\d+:[\d.]+\d|[-]?\d+(?:\.\d+)?', body):
    if x in Q or x.lstrip('-') in Q: ok += 1
    else: bad.append(x)
print('measured numbers used in the text: %d of %d in numbers.tex; quoted numbers: %d; without a source: %s' % (len(used), len(M), ok, bad))
# independent look at some of them from the tables
S = [list(map(float, l.split(','))) for l in open(R + '/tables/season_times.csv').read().split('\n')[1:] if l]; N = json.load(open(R + '/numbers.json')); n = len(S); w = [1 / s[4] ** 2 for s in S]; W = sum(w); mx = sum(a * s[2] for a, s in zip(w, S)) / W; my = sum(a * s[3] for a, s in zip(w, S)) / W; b = sum(a * (s[2] - mx) * (s[3] - my) for a, s in zip(w, S)) / sum(a * (s[2] - mx) ** 2 for a, s in zip(w, S)); chi = sum(a * (s[3] - my - b * (s[2] - mx)) ** 2 for a, s in zip(w, S))
print('from the table of season times: period %.7f (paper %.7f), chi2 %.1f (paper %.1f), seasons %d (paper %d)' % (b, N['P'], chi, N['chi1'], n, N['seasons'])); assert abs(b - N['P']) < 2e-7 and n == N['seasons'] and abs(chi - N['chi1']) < 1
print('ALL OK' if not bad else 'NOT OK'); sys.exit(bool(bad))
