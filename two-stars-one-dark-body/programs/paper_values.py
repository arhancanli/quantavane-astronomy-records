"""All numbers of the paper, taken from ../results and ../data. Used by make_paper.py and check_numbers.py."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import *
from datetime import datetime
Q5 = ('lo95', 'lo68', 'med', 'hi68', 'hi95')
def day(x, year=False): d = datetime.strptime(x, '%Y-%m-%d'); return '%d %s' % (d.day, d.strftime('%B'))+(' %d' % d.year if year else '')
def days(L, a, b):
    """dates of a list between two months of 2027, months written once"""
    D = [datetime.strptime(x, '%Y-%m-%d') for x in L]; D = [d for d in D if d.year == 2027 and a <= d.month <= b]; o = []
    for m in range(a, b+1):
        k = [str(d.day) for d in D if d.month == m]
        if k: o.append(', '.join(k)+' '+datetime(2027, m, 1).strftime('%B'))
    return ', '.join(o)
def values():
    V = {}; G = rows('gaia_archive_rows.csv'); FP = result('first_program.json'); BR = result('dark_brightness.json'); OD = result('observing_dates.json')
    for t, s in (('a', S1), ('b', S2)):
        F = result('fit_%s.json' % s); V.update({t+'.'+k: v for k, v in F['best'].items()}); V.update({'%s.%s.%s.%s' % (t, g, k, n): x for g in ('chain', 'boot') for k, q in F[g].items() for n, x in zip(Q5, q)}); V[t+'.im2_'] = F['best']['im2']
        small = 'im1' if F['best']['im1'] < 90 else 'im2'; V[t+'.tilt'], V[t+'.tilt2'] = F['best'][small], F['best']['im2' if small == 'im1' else 'im1']; V[t+'.visits'] = F['visits']
        V[t+'.chi_sum'] = F['best']['chi_pos']+F['best']['chi_rv']; V.update({t+'.'+k: F[k] for k in F if k[:3] in ('deg', 'bic', 'sca')}); V[t+'.Kout'], V[t+'.sKout'], V[t+'.Kexp'] = F['outer_velocity']; V[t+'.Kout_abs'] = abs(V[t+'.Kout'])
        P = np.array(F['profile'])[:, :2]; P = P[np.argsort(P[:, 0])]; lo = P[P[:, 0] <= F['best']['P2']]; V[t+'.P_low9'] = float(np.interp(-9, -lo[:, 1], lo[:, 0])); V.update({'%s.dchi_%d' % (t, x): float(y) for x, y in P})
        V.update({t+'.f.'+k: v for k, v in FP[s].items()}); V[t+'.f.gain_ratio'] = FP[s]['gain']/FP[s]['shuffle_max']; V[t+'.f.sig_star'] = abs(FP[s]['R']-FP[s]['R_star'])/np.hypot(FP[s]['sR'], .08)
        for r in G:
            if r['source_id'] == s:
                try: x = float(r['value'])
                except ValueError: x = r['value']
                V['%s.g.%s.%s%s' % (t, r['table'].split('.')[1] if 'dr4' in r['table'] else 'dr3_'+r['table'].split('.')[1], r['column'], '' if r['row'] in ('0', '1') and s == S1 else '.'+r['row'] if 'masses' in r['table'] else '')] = x
        d, r = positions(s), velocities(s); V[t+'.span'] = d['t'].max()-d['t'].min(); V[t+'.err'] = np.median(d['s']); V[t+'.rv_err'] = np.median(r['e']); V[t+'.dist'] = 1000/F['best']['plx']; V[t+'.period_ratio'] = F['best']['P2']/F['best']['P1']
        D = result('dark_spectra_%s.json' % s); C = D['cases']; V[t+'.templates'] = D['templates']; V[t+'.dark_v'] = D['dark_v']; V[t+'.dark_spec'] = D['dark_spec']; V[t+'.share'] = 100*D['share']
        for k in C[0]: V['%s.hs.%s.min' % (t, k)] = min(c[k] for c in C); V['%s.hs.%s.max' % (t, k)] = max(c[k] for c in C)
        q = sorted(c['chi_v_freed'] for c in C); V[t+'.hs.freed2'] = q[1]; V[t+'.hs.light_pct.min'], V[t+'.hs.light_pct.max'] = 100*V[t+'.hs.light_G.min'], 100*V[t+'.hs.light_G.max']; V[t+'.hs.dspec.min'] = V[t+'.hs.chi_spec.min']-D['dark_spec']; V[t+'.hs.dspec.max'] = V[t+'.hs.chi_spec.max']-D['dark_spec']; V[t+'.w01'], V[t+'.w04'] = D['small'][0], D['small'][3]
        B = BR[s]; V.update({t+'.br.'+k: v for k, v in B.items() if not isinstance(v, list)}); V[t+'.br.sc_lo'], V[t+'.br.sc_hi'] = min(B['scatter']), max(B['scatter']); V[t+'.br.red'] = B['reddening'][1]; V[t+'.br.mh'], V[t+'.br.mh_cal'] = B['mh']; k3 = [B[k][0] for k in ('j_m', 'h_m', 'ks_m')]; V[t+'.br.ir_lo'], V[t+'.br.ir_hi'] = min(k3), max(k3); V[t+'.br.ir_sc'] = max(B[k][1] for k in ('j_m', 'h_m', 'ks_m'))
        A = result('false_alarms_%s.json' % s); V.update({'%s.al.%s.%s' % (t, g, k): v for g in ('degree1', 'degree3') for k, v in A[g].items()}); V[t+'.al.n'] = A['quiet']['stars']; V[t+'.al.qmax'] = A['quiet']['gains'][-1]; V[t+'.al.q2'] = A['quiet']['gains'][-2]; V.update({'%s.al.%s.%s' % (t, k, n): x for k in ('period', 'mass') for n, x in zip(('lo', 'med', 'hi'), A['put_in'][k])})
        T = result('dark_triples_%s.json' % s)['kinds']; V[t+'.tr'] = T
        V[t+'.max_JanApr'], V[t+'.min_JanApr'] = days(OD[s+'_maximum'], 1, 4), days(OD[s+'_minimum'], 1, 4); V[t+'.max_Jan'] = days(OD[s+'_maximum'], 1, 1); V[t+'.max_JanFeb'] = days(OD[s+'_maximum'], 1, 2); V[t+'.max_AugDec'] = days(OD[s+'_maximum'], 8, 12); V[t+'.max_err'] = OD[s+'_maximum_error']; V[t+'.min_err'] = OD[s+'_minimum_error']; V[t+'.span27'] = OD['span_'+s]
        for m in OD['months_'+s]: V['%s.month%d' % (t, m[0])], V['%s.month%d.lo' % (t, m[0])], V['%s.month%d.hi' % (t, m[0])] = m[1:]
    for k in ('maximum', 'minimum'): V['a.outer_'+k], V['a.outer_%s_err' % k], V['a.outer_%s_v' % k] = day(OD['outer_'+k][0]), OD['outer_'+k][1], OD['outer_'+k][2]
    V['a.outer_swing'] = V['a.outer_maximum_v']-V['a.outer_minimum_v']
    a = 'a.g.nss_masses.'; V['a.g.mJ'] = V[a+'m2']*MJ; b = 'b.g.nss_masses.'; two = [k[len(b)+3:] for k in V if k.startswith(b+'m2_lower') and V[k] < .05][0]; two = '.'+two.split('.')[-1]; V['b.g.mJ_lo'], V['b.g.mJ_hi'] = V[b+'m2_lower'+two]*MJ, V[b+'m2_upper'+two]*MJ; V['b.g.pair'] = V[b+'m1'+two] if b+'m1'+two in V else (V[b+'m1_lower'+two]+V[b+'m1_upper'+two])/2
    V['a.g.mJ_again'] = dark(V['a.g.nss_multiple_orbits.semi_major_axis2'], V['a.g.nss_multiple_orbits.period2'], V['a.g.gaia_source.parallax'], V[a+'m1'])*MJ
    m, o = 'b.g.nss_multiple_orbits.', 'b.g.dr3_gaia_source.'; V['b.dpm'], V['b.sdpm'] = np.hypot(V[m+'pmra']-V[o+'pmra'], V[m+'pmdec']-V[o+'pmdec']), np.hypot(V[m+'pmra_error'], V[o+'pmra_error'])
    for t, s, h in (('a', S1, .75), ('b', S2, .71)): V[t+'.M1_used'], V[t+'.f.M1_used'] = HOST[s][0], h; E = [r for r in csv.DictReader(open(os.path.join(HERE, '..', 'tables', 'velocity_extremes.csv'))) if r['star'] == s and r['orbit'] == 'pair']; V[t+'.vmax'], V[t+'.vmin'] = [float([r for r in E if r['extreme'] == x][0]['velocity_km_s']) for x in ('maximum', 'minimum')]
    o = ''
    for x, y in zip(V['a.tr'], V['b.tr']): o += x['kind'].replace('Jupiter masses', '$M_{\\rm Jup}$')+''.join(' & %d & %d & %d & %d & %d' % (z['called_dark'], *[z['struck'][k] for k in ('mass', 'velocity', 'inner', 'light')]) for z in (x, y))+'\\\\\n'
    V['TRIPLES'] = o; M = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']; c = ['%s $%+.2f$ (%+.2f, %+.2f)' % (M[m-1], V['a.month%d' % m], V['a.month%d.lo' % m], V['a.month%d.hi' % m]) for m in range(1, 13)]; q = lambda L: ' & '.join(L).replace('(', '($').replace(', ', '$, $').replace(')', '$)'); V['MONTHS'] = '\\\\'.join(q(c[k:k+4]) for k in (0, 4, 8))
    T = V['a.tr']+V['b.tr']; st = [x for x in T if 'dark' not in x['kind']]; V['tr.stars'] = sum(x['tried'] for x in st); V['tr.stars_dark'] = sum(x['called_dark'] for x in st)
    for m in ('11', '25', '60'): V['tr.d'+m] = sum(x['called_dark'] for x in T if ', %s Jupiter' % m in x['kind']); V['tr.n'] = 2*T[0]['tried']
    tw = [x for x in T if 'twin' in x['kind']]; V['tr.twin'] = sum(x['tried'] for x in tw); V['tr.twin_v'] = sum(x['struck']['velocity'] for x in tw); V['tr.twin_l'] = sum(x['struck']['light'] for x in tw); V['tr.twin_m'] = sum(x['struck']['mass'] for x in tw)
    U = json.load(open(DATA+'search_ratios.json')); V.update({'s.'+k+'.'+n: v for k, q in U.items() if isinstance(q, dict) for n, v in q.items()}); [V.__setitem__('s.%s.ratio' % k, U[k]['found']/U[k]['expected']) for k in ('fixed_before', 'light_cut_one_side', 'same_cut')]
    for r in rows('known_objects.csv'): V['k.'+r['key']+'.m'], V['k.'+r['key']+'.P'], V['k.'+r['key']+'.Pin'] = [float(r[c]) if r[c] else np.nan for c in ('mass_jupiter', 'outer_period_days', 'pair_period_days')]
    return V
