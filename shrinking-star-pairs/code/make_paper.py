"""numbers.json -> numbers.tex. Usage: python3 make_paper.py; then run a LaTeX program on paper.tex"""
import os, json
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); N = json.load(open(R + '/numbers.json')); M = {}
W = {'1': 'One', '2': 'Two', '3': 'Three', '5': 'Five', '0': 'Zero'}
def nm(k): return ''.join(W.get(c, c) for c in k.replace('_', ''))
def th(n): return '{:,}'.format(n).replace(',', r'\,') if n >= 10000 else str(n)
for k in list(N):
    if k.endswith('_s') and k[:-2] + '_l' in N and k[:-2] + '_q' in N:
        b = k[:-2]; n = 'n' + nm(b); M[n + 'S'], M[n + 'L'] = th(N[b + '_s']), th(N[b + '_l']); q, e = N[b + '_q'], N[b + '_e']; M[n + 'Q'], M[n + 'E'] = ('%.2f' % q, '%.2f' % e) if e < .05 else ('%.1f' % q, '%.1f' % e)
for k in ('scanned', 'usable', 'n_short', 'n_long', 'n_p1', 'n_p2', 'n_p3', 'list', 'list_meas', 'conf2', 'n_one', 'v1_n', 'v1_c', 'v2_n', 'v2_c', 'v3_n', 'v3_c', 'S1_drawn', 'S1_usable', 'S0_drawn', 'S0_usable', 'g_n', 'g_up', 'g_down', 'disk_list', 'disk_scanned', 'disk_usable_long', 'disk_usable_short', 'disk_able_long', 'disk_able_short', 'disk_meas', 'near5', 'five_n'):
    if k in N: M['x' + nm(k)] = th(N[k])
def pr(p): return '%.4f' % p if p >= 5e-4 else r'%s\times10^{%d}' % tuple(('%.0e' % p).replace('e', ' ').split()[0:1] + [int(('%.0e' % p).split('e')[1])])
M['xpOne'] = pr(N['S1_3_p']); M['xpDisk'] = pr(N['disk_p']); M['xps'] = '%.1f' % N['S1_ps']; M['xpl'] = '%.1f' % N['S1_pl']; M['xfs'] = '%.0f' % N['frac_s']; M['xfl'] = '%.0f' % N['frac_l']; M['xex'] = '%.0f' % N['excess_share']; M['xmI'] = '%.3f' % N['mI']; M['xmA'] = '%.3f' % N['mA']; M['xmdot'] = '%.0f' % (N['mdot'] * 1e6); M['xmth'] = '%.1f' % (N['mth'] * 1e6); M['xtkh'] = '%.0f' % (N['tkh'] / 1e6); M['xmr'] = '%.0f' % (N['mdot'] / N['mth'])
open(R + '/numbers.tex', 'w').write('\n'.join(r'\newcommand{\%s}{%s}' % (k, v) for k, v in M.items()) + '\n'); print(len(M), 'numbers')
