import csv, json, os, sys, collections; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, rule, hb, bg
T0 = hb.T0
R = os.path.dirname(os.path.abspath(__file__)); nb = json.load(open(R + '/neigh.json')) if os.path.exists(R + '/neigh.json') else {}; px = json.load(open(R + '/pix.json')) if os.path.exists(R + '/pix.json') else {}; rows = []
EYE = dict(H034='EYE CHECK: a 210 ppt eclipse at closest approach, its time drifting between sectors, makes this signal; tide not shown', H062='EYE CHECK: a narrow 17 ppt eclipse-like dip near +0.06 carries much of this signal', H090='EYE CHECK: a 110-140 ppt eclipse at +0.38, its time drifting between sectors, makes this signal; not a tidal pulse', H071='EYE CHECK: eclipses about every quarter of the given period', H005='EYE CHECK: a 158-200 ppt eclipse at closest approach dominates; the tidal part is small', H093='EYE CHECK: one sector only; wide dip with a small eclipse on it')
Q2 = {x['label']: x['verdict'] for x in csv.DictReader(open(R + '/logs/result_pass2.csv'))}
def seen(l, k, b, d):
    'passages observed: closest approaches with at least half of the pulse core covered by data, counted BEFORE eclipses are masked'
    if 'fail' in d: return 0
    o = bg.orb(b); S = hb.segments(hb.read(f'{R}/lc/{l}.npz', k)[0]); t = np.concatenate([s[1] for s in S]); cad = np.concatenate([np.full(len(s[1]), np.median(np.diff(s[1]))) for s in S]); tpb = T0 + o['tp']; tm = tpb + np.round((np.median(t) - tpb) / o['P']) * o['P']; x = (t - tm) / (o['P'] + d['dP']) - d['off']; c = np.round(x); h = max(.5 * d['W'], .02); g = np.abs(x - c) < h; return int(sum(np.sum(cad[g & (c == q)]) / o['P'] > h for q in np.unique(c)))
C = collections.defaultdict(list); CF = collections.defaultdict(list)
for b in csv.DictReader(open(R + '/blind.csv')):
    l = b['label']
    if not os.path.exists(f'{R}/res3/{l}_s.json'): continue
    fz = rule.combine(*(json.load(open(f'{R}/res/{l}_{k}.json')) for k in 'cs')); c, s = (json.load(open(f'{R}/res3/{l}_{k}.json')) for k in 'cs'); [x.update(passages=seen(l, kk, b, x)) for kk, x in (('c', c), ('s', s))]; v, note, k = rule.combine(c, s); CF[fz[0]].append(l); d = c if k == 'c' else s; C[v].append(l); r = dict(label=l, verdict=v, phase_offset='', amplitude_ppm='', significance_z='', T_over_null99='', p_null='', orientation_deg='', orientation_err='', orientation_minus_given='', eclipses='no', n_sectors=0, n_passages=0, note=note, flux={'c': 'corrected', 's': 'simple'}[k], P=round(float(b['P']), 4), e=b['e'], gaia_neighbours_42as=nb.get(l, {}).get('n', ''), verdict_frozen_run=fz[0])
    if 'fail' not in d:
        ns = len({x[0] for x in d['used'] if not str(x[2]).startswith('ERR')}); r.update(n_sectors=ns, n_passages=d['passages'], significance_z=round(d['z'], 1), T_over_null99=round(d['Tpred'] / d['n99'], 2), p_null=round(d['p'], 4)); q = [x for x in (c, s) if 'fail' not in x]; ec = max((x['ecl'] for x in q), key=len)
        if ec:
            r['eclipses'] = 'yes'; dep = max(x[2] for x in ec); note += f"; eclipse-like dips at phase {', '.join('%+.2f' % x[0] for x in ec)}, up to {dep:.0f} ppm" + (' (deeper than the pulse)' if dep > d['amp'] else '')
        xd = d.get('extra_dip', [0] * 5)
        if v.startswith('PULSE') and xd[0] > max(40, .15 * d['Tany_tot']) and xd[4] >= .7 and xd[3] > .25 * d['any_amp']: note += f"; narrow dip on top of the pulse at phase {xd[1]:+.2f}, {xd[3]:.0f} ppm (eclipse or shape misfit)"; r['eclipses'] = 'maybe' if r['eclipses'] == 'no' else r['eclipses']
        if v == 'PULSE AT OTHER PHASE' or 'orientation' in note and d['Tany_tot'] > d['Tpred_tot'] * 1.05: r.update(phase_offset=round(d['any_off'], 3), amplitude_ppm=round(d['any_amp']), orientation_deg=round(d['any_w']), orientation_err=10, orientation_minus_given=round((d['any_w'] - float(b['w_deg']) + 90) % 180 - 90))
        elif v == 'PULSE AT PREDICTED TIME' or 'near the predicted' in note or 'marginal' in note or 'repeat' in note: r.update(phase_offset=round(d['off'], 3), amplitude_ppm=round(d['amp']), orientation_deg=round(d['w_lc']), orientation_err=round(d['w_lc_e']), orientation_minus_given=round(d['dw']))
        if v.startswith('PULSE') and 'fail' not in s:
            a = [(z, *x) for z, x in s['amp_sec'].items() if x[1] < .25]
            if len(a) > 1: sp = max(abs(x[1] - y[1]) / np.hypot(x[2], y[2]) for x in a for y in a); note += f"; depth per sector (simple flux, relative) {' '.join('S%s %.2f+-%.2f' % x for x in a)}" + (' DIFFER' if sp > 4 and max(x[1] for x in a) > 1.3 * max(min(x[1] for x in a), .01) else '')
        if l in px and isinstance(px[l], list): note += '; pixels: ' + ', '.join(f'S{x[0]} offset {x[2]}+-{x[3]} arcsec' for x in px[l] if len(x) == 5)
    if l in EYE: note += '; ' + EYE[l]; r['eclipses'] = 'yes'
    r['note'] = note; r['verdict_second_pass'] = Q2.get(l, ''); rows.append(r)
with open(R + '/result.csv', 'w', newline='') as f: w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
print('stars', len(rows)); [print(len(x), v, ' '.join(x)) for v, x in sorted(C.items())]
print('FROZEN RUN:'); [print(len(x), v, ' '.join(x)) for v, x in sorted(CF.items())]; print('changed by the eclipse step:', [(r['label'], r['verdict_frozen_run'], '->', r['verdict']) for r in rows if r['verdict'] != r['verdict_frozen_run']])
if len(sys.argv) > 1:
    for r in rows:
        if sys.argv[1] in ('all', r['verdict'].split()[0], r['verdict']): print(r['label'], r['verdict'][:14], 'P%s e%.2f' % (r['P'], float(r['e'])), 'off', r['phase_offset'], 'A', r['amplitude_ppm'], 'z', r['significance_z'], 'T/n', r['T_over_null99'], 'p', r['p_null'], 'w', r['orientation_deg'], '+-', r['orientation_err'], 'dw', r['orientation_minus_given'], 'sec', r['n_sectors'], 'pas', r['n_passages'], r['flux'][0], 'nb', r['gaia_neighbours_42as'], r['note'][:230])

base = {r['label']: r['verdict'] for r in rows}; AL = {}
for l in base:
    cs = [json.load(open(f'{R}/res3/{l}_{k}.json')) for k in 'cs']; b = next(x for x in csv.DictReader(open(R + '/blind.csv')) if x['label'] == l); [x.update(passages=seen(l, kk, b, x)) for kk, x in zip('cs', cs)]; AL[l] = cs
print('threshold sensitivity (labels that enter or leave PULSE AT PREDICTED TIME):')
for nm, ch in (('strict null 2.0', dict(k=2.)), ('null 1.1', dict(k=1.1)), ('rho 0.8', dict(rho=.8)), ('rho 0.6', dict(rho=.6)), ('orientation 15 deg', dict(dw=15.)), ('harm 0.5', dict(harm=.5))):
    q = {**rule.PAR, **ch}; P0 = 'PULSE AT PREDICTED TIME'; n = {l: rule.combine(*AL[l], q)[0] for l in AL}; print('  ', nm, 'out:', [l for l in n if base[l] == P0 != n[l]], 'in:', [l for l in n if base[l] != P0 == n[l]])
