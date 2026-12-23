"""Fills ../tex/paper_template.tex with the numbers of paper_values.py -> ../tex/paper.tex. usage: python make_paper.py"""
import sys, os, re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paper_values import values, HERE
def fmt(x, f):
    if isinstance(x, str): return x
    if f.startswith('c'): return format(int(round(x)), ',').replace(',', '{,}')
    s = format(x, f); return s if float(s) != 0 else s.replace('-', '')
def render(text, V): return re.sub(r'<<([^|>]+)\|?([^>]*)>>', lambda m: fmt(V[m[1]], m[2] or 's'), text)
if __name__ == '__main__':
    T = os.path.join(HERE, '..', 'tex', ''); V = values(); t = open(T+'paper_template.tex').read(); miss = [k for k in re.findall(r'<<([^|>]+)', t) if k not in V]
    if miss: sys.exit('missing: %s' % miss)
    open(T+'paper.tex', 'w').write(render(t, V)); print('RESULT make_paper: %d numbers filled' % len(re.findall('<<', t)))
