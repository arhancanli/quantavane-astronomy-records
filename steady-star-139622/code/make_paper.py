"""numbers.json -> numbers.tex (every measured number in the text is a macro). Usage: python3 make_paper.py; then run a LaTeX program on paper.tex"""
import os, json
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); N = json.load(open(R + '/numbers.json')); M = {}
def par(v, e, d): return ('%.' + str(d) + 'f(%d)') % (v, round(e * 10 ** d))
def sci(v, p=1):
    s = ('%.' + str(p) + 'e') % v; a, b = s.split('e'); return r'%s\times10^{%d}' % (a, int(b))
M['nP'] = par(N['P'], N['eP'], 7); M['nPs'] = '%.6f' % N['P']; M['nT'] = par(N['T0'], N['eT0'], 4); M['nRate'] = '%+.1f' % (N['rate'] * 1e7); M['neRate'] = '%.1f' % (N['erate'] * 1e7); M['nLim'] = '%.1f' % (N['limit3'] * 1e7); M['nFac'] = '%d' % (int(N['factor'] / 50) * 50)
M['nThree'] = str(N['n3']); M['nFour'] = str(N['n4']); M['nS'] = str(N['seasons']); M['nChi'] = '%.1f' % N['chi1']; M['nDof'] = str(N['dof1']); M['nFloor'] = '%.1f' % N['floor_min']; M['nRms'] = '%.1f' % N['rms_min']
M['nPthree'] = par(N['P3'], N['eP3'], 7); M['nPfour'] = par(N['P4'], N['eP4'], 7); M['nYthree'] = '%.1f' % N['yr3']; M['nYfour'] = '%.1f' % N['yr4']; M['ndP'] = '%+.1f' % (N['dP34'] * 1e6); M['nedP'] = '%.1f' % (N['edP34'] * 1e6); M['ndPold'] = '%d' % round(N['dP34_17'] * 1e6 / 100) + '00' if False else '%d' % (round(N['dP34_17'] * 1e6 / 10) * 10)
M['nLate'] = '%.1f' % N['late']; M['nShift'] = '%.1f' % N['shift_late_d']; M['nPlate'] = '%.4f' % N['P17_late']; M['nMax'] = '%.1f' % N['mir_max']; M['nMr'] = '%+.1f' % (N['mir_rate'] * 1e7); M['neMr'] = '%.1f' % (N['mir_erate'] * 1e7)
M['nDa'] = '%.2f' % N['depth1']; M['nDb'] = '%.2f' % N['depth2']; M['nWh'] = '%.1f' % N['width1_h']; M['nWp'] = '%.1f' % (100 * N['width1_ph']); M['nMag'] = '%.2f' % N['mag']
M['nG'] = str(N['nG']); M['nPG'] = '%.5f' % N['PG']; M['nGlo'] = '%.5f' % N['PG_lo']; M['nGhi'] = '%.5f' % N['PG_hi']; M['nGc'] = '%.5f' % N['PGcat']; M['neGc'] = '%.5f' % N['ePGcat']; M['nGold'] = '%.4f' % N['P17_G']; M['nGy'] = '%.1f' % N['yrG']; M['ndG'] = '%.0f' % N['dG_min']; M['nedG'] = '%.0f' % N['edG_min']; M['nGx'] = '%d' % round(N['chiG_const']); M['nGo'] = '%d' % (round(N['chiG_17'] / 10) * 10); M['nGd'] = str(N['nG'] - 4)
M['nK'] = {9: 'nine'}.get(N['KB'], str(N['KB'])); M['nKr'] = '%.0f' % (N['KB_rms'] * 1e6); M['nKx'] = '%.1f' % N['KB_chi']; M['nKreal'] = '%.2f' % (N['KB_real'] * 1e4); M['nKc'] = '%.2f' % (N['KB_const'] * 1e4); M['nKm'] = '%.2f' % (N['KB_mean'] * 1e4); M['nKs'] = '%.2f' % (N['KB_std'] * 1e4); M['nRead'] = '%.2f' % (N['slope_read'] * 1e4); M['nKn'] = str(N['KB_n']); M['nCl'] = '%.0f' % N['chi_const_line']
e = N['ecl_nights']; M['nEmin'], M['nEmax'] = str(min(e.values())), str(max(e.values())); M['nEtwo'] = str(e['2002'])
tab = [x.split(',') for x in open(R + '/tables/season_periods_by_waves.csv').read().split('\n')[1:] if x]; W = {int(float(x[0])): x for x in tab}
for nm, k in (('Five', 5), ('Eight', 8), ('Ten', 10), ('Fourteen', 14)): M['nW' + nm] = '%.2f' % (float(W[k][2]) * 1e4); M['nR' + nm] = '%.0f' % (float(W[k][6]) * 1e6)
open(R + '/numbers.tex', 'w').write('\n'.join(r'\newcommand{\%s}{%s}' % (k, v) for k, v in M.items()) + '\n'); print(len(M), 'numbers')
rows = [x.split(',') for x in open(R + '/tables/season_periods.csv').read().split('\n')[1:] if x]
open(R + '/tab.tex', 'w').write('\n'.join(r'%s & %.5f(%d) & %.5f & %.5f & %.5f(%d)\\' % (r[0], float(r[1]), round(float(r[2]) * 1e5), float(r[3]), float(r[4]), float(r[5]), round(float(r[6]) * 1e5)) for r in rows) + '%\n')
