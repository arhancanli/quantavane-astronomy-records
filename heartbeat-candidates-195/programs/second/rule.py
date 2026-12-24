"""the acceptance rule. single(d): verdict from one flux; combine(c, s): corrected + simple-aperture."""
PAR = dict(p=.003, k=1.3, tmin=12., rho=.7, rep=.6, dw=30., harm=.35, lim=600., pmaybe=.03)
def single(d, q=PAR):
    if 'fail' in d: return 'UNCLEAR', d['fail']
    ecl = len(d['ecl']) > 0; tn = d['Tpred']; ta = d['Tany']; sig = tn >= max(q['k'] * d['n99'], q['tmin']) and d['p'] <= q['p'] + 1.01 / d['nnull']; siga = ta >= max(1.25 * d['any_nullmax'], q['tmin'] + 6); rep = d['nexp'] >= 2 and d['nrep'] >= max(2, q['rep'] * d['nexp']) and d['top'] < .9; sh = d['Tpred_tot'] / max(d['Tharm'], 1); dwok = abs(d['dw']) <= q['dw'] + 2 * d['w_lc_e']
    aoff = abs(d['any_off']) > d['tol'] * 1.05
    if sig and d['rho'] >= q['rho'] and dwok and sh >= q['harm']: return ('PULSE AT PREDICTED TIME', '') if rep and d['passages'] >= 2 else ('UNCLEAR', 'pulse at the predicted time, but it does not repeat in enough passages')
    if siga or (sig and d['rho'] < q['rho'] and ta >= 1.25 * d['any_nullmax']):
        if d['Tany_tot'] / max(d['Tharm'], 1) < q['harm']: return 'UNCLEAR', 'variation tied to the period, but not of pulse shape'
        if d['rho_w'] >= q['rho'] or not aoff: return 'UNCLEAR', 'pulse near the predicted time, but orientation does not fit the orbit'
        return 'PULSE AT OTHER PHASE', f"at phase {d['any_off']:+.2f}"
    if sig: return 'UNCLEAR', 'weak pulse-like signal at the predicted time that fails the shape test'
    if d['p'] <= q['pmaybe'] and tn > 6: return 'UNCLEAR', 'marginal signal at the predicted time'
    if d['passages'] < 2: return 'UNCLEAR', 'fewer than two passages observed'
    if d['limit'] > q['lim']: return 'UNCLEAR', f"a pulse below {d['limit']:.0f} ppm would be missed"
    return 'NO PULSE', f"limit {d['limit']:.0f} ppm"
def combine(c, s, q=PAR):
    a, b = single(c, q), single(s, q); P, O, N, U = 'PULSE AT PREDICTED TIME', 'PULSE AT OTHER PHASE', 'NO PULSE', 'UNCLEAR'
    if a[0] == P and b[0] == P: k = 'c' if c['z'] >= s['z'] else 's'; return P, 'both fluxes', k
    for x, y, k, d in ((a, b, 'c', s), (b, a, 's', c)):
        if x[0] == P: return (U, 'the two fluxes disagree: ' + x[0] + ' / ' + y[0], k) if y[0] == O else (P, f"only in {'corrected' if k == 'c' else 'simple-aperture'} flux; other: {y[1] or y[0]}", k)
    for x, y, k in ((a, b, 'c'), (b, a, 's')):
        if x[0] == O: return (O, x[1], k) if y[0] == O or 'orientation' not in y[1] else (U, y[1], k)
    if N in (a[0], b[0]) and not any('fit' in v[1] or 'marginal' in v[1] or 'shape' in v[1] or 'repeat' in v[1] for v in (a, b)): return N, (a if a[0] == N else b)[1], 'c' if a[0] == N else 's'
    return U, '; '.join(sorted({v[1] for v in (a, b) if v[0] == U})) or 'conflict', 'c'
