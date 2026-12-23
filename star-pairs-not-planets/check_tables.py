"""Second look at tables 1 and 2 from the Gaia orbits: recomputes period agreement, time of conjunction, companion mass and direction, counts the decoys, and tests what the assumed masses of the stars do.
Reads input/*.csv and table*.csv. Run after make_tables.py: python3 check_tables.py   (Python 3, no other packages needed)"""
import csv, math, os, collections, random
H = os.path.dirname(os.path.abspath(__file__)); rd = lambda n: list(csv.DictReader(open(os.path.join(H, n)))); F = lambda x: float(x) if x not in ('', None) else 0.0
T0GAIA = 2457936.875   # J2017.5, the zero of t_periastron in the DR4 orbits
A = {r['candidate']: r for r in rd('input/candidates_360.csv')}; G = collections.defaultdict(list)
for o in rd('input/gaia_dr4_orbits.csv'): G[o['source_id']].append(o)
def conj(o, side):   # side 90: companion in front, 270: companion behind
    e = F(o['eccentricity']); nu = math.radians(side - F(o['arg_periastron'])); E = 2 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2))
    return T0GAIA + F(o['t_periastron']) + F(o['period']) * (E - e * math.sin(E)) / (2 * math.pi)
def wrap(x): return x - round(x)
def offset(r, o, side):
    P, Po = F(r['period_d']), F(o['period']); eP = F(r['period_error_d']) or 1e-4 * P
    return wrap((F(r['epoch_bjd']) - conj(o, side)) / (P if eP <= F(o['period_error']) else Po))
def mass(m1, f):     # companion mass from the mass function, solar masses
    lo, hi = 1e-6, 1e3
    for _ in range(80):
        m = (lo + hi) / 2
        if m ** 3 / (m1 + m) ** 2 > f: hi = m
        else: lo = m
    return lo
def m2(r, o):
    m1, P, e = F(r['m1_sun']), F(o['period']), F(o['eccentricity'])
    if F(o['semi_amplitude_secondary']) and 'SB2' in o['solution_type']: return m1 * F(o['semi_amplitude_primary']) / F(o['semi_amplitude_secondary'])
    if F(o['semi_amplitude_primary']) and ('SB' in o['solution_type']): return mass(m1, 1.0361e-7 * F(o['semi_amplitude_primary']) ** 3 * P * (1 - e * e) ** 1.5)
    return mass(m1, (F(o['semi_major_axis']) / F(o['parallax'])) ** 3 / (P / 365.25) ** 2) if F(o['parallax']) else 0
bad = 0
for tab in ('table1_pairs_of_stars.csv', 'table2_star_or_brown_dwarf.csv'):
    n = collections.Counter(); worst = [0, 0]; T = rd(tab)
    for t in T:
        r = A[t['candidate']]; o = min((o for o in G[r['gaia_dr4_id']] if o['solution_type'] == r['orbit_type']), key=lambda o: abs(F(o['period']) - F(r['gaia_period_d'])))
        P, Po = F(r['period_d']), F(o['period']); s = max(math.hypot(F(o['period_error']), F(r['period_error_d']) or 1e-4 * P), 3e-5 * P); err = F(r['time_offset_error_cycles'])
        x = min((offset(r, o, q) for q in ((90, 270) if r['conjunctions_allowed'] == '2' else (90,))), key=abs); m = m2(r, o)
        ok = dict(period=abs(P - Po) < 3 * s and s < 0.01 * P, time=abs(x) < 3 * err and abs(x) < 0.1, mass=abs(m / F(r['m2_sun']) - 1) < 0.06, limit=(F(r['m2_low_sun']) > 0.0764) == (tab[5] == '1'))
        front = False
        for q in G[r['gaia_dr4_id']]:   # velocity orbits of the same star and period
            if q['solution_type'].startswith('SB') and F(q['semi_amplitude_primary']) >= 5 * F(q['semi_amplitude_primary_error']) > 0 and abs(F(q['period']) - P) < 3 * max(math.hypot(F(q['period_error']), F(r['period_error_d']) or 1e-4 * P), 3e-5 * P): front = abs(offset(r, q, 90)) < abs(offset(r, q, 270)) or front
        own = F(r['own_fit_K_kms']) >= 5 * F(r['own_fit_K_error_kms']) > 0
        ok['direction'] = t['direction_known_from'] == ('both' if front and own else 'Gaia velocity orbit' if front else 'own fit' if own else 'not known')
        for k, v in ok.items(): n[k] += v
        if not all(ok.values()): bad += 1; print('  differs:', t['candidate'], [k for k, v in ok.items() if not v], round(x, 4), round(m, 3), r['m2_sun'])
        worst = [max(worst[0], abs(x - F(r['time_offset_cycles']))), max(worst[1], abs(m / F(r['m2_sun']) - 1))]
    print(tab, 'rows', len(T), 'agree in', dict(n), '| largest difference in time offset %.5f cycles, in mass %.1f percent' % (worst[0], 100 * worst[1]))
B = rd('input/blind_test.csv'); acc = lambda k: sum(b['verdict'] in ('STAR', 'SUBSTELLAR') for b in B if b['kind'] == k); num = lambda k: sum(b['kind'] == k for b in B)
for k in ('period decoy', 'time decoy'): print(k, 'accepted', acc(k), 'of', num(k))
ex = 0.0   # accepted time decoys expected from the width of the windows alone
for r in A.values():
    if r['rule_verdict'] not in ('STAR', 'SUBSTELLAR', 'BACK', 'T-DIFF'): continue
    o = min((o for o in G[r['gaia_dr4_id']] if o['solution_type'] == r['orbit_type']), key=lambda o: abs(F(o['period']) - F(r['gaia_period_d']))); w = min(0.1, 3 * F(r['time_offset_error_cycles']))
    x = [offset(r, o, q) for q in ((90, 270) if r['conjunctions_allowed'] == '2' else (90,))]; ex += sum(any(abs(wrap(v + 0.12 + 0.76 * (k + 0.5) / 1000)) < w for v in x) for k in range(1000)) / 1000
print('time decoys expected to pass from the width of the windows: %.1f' % ex)
C = [b for b in B if b['kind'] == 'confirmed planet']; w = sum(b['verdict'] != 'NO-ORBIT' for b in C); print('confirmed planets', len(C), 'called a star', sum(b['verdict'] == 'STAR' for b in C), 'with any DR4 orbit', w, '95 percent limit on the rate %.1f percent' % (100 * (1 - 0.05 ** (1 / w))))
# the stars whose mass is assumed: what if all of them had 0.9 solar masses with an error of 20 percent?
def low(r, o, m, s, n=4000):   # two-sigma lower limit of the companion mass
    g = random.Random(1); L = []
    for _ in range(n):
        q = dict(o); q['semi_amplitude_primary'], q['semi_major_axis'] = (max(g.gauss(F(o[k]), F(o[k + '_error'])), 1e-6) if F(o[k]) else 0 for k in ('semi_amplitude_primary', 'semi_major_axis')); L.append(m2(dict(m1_sun=max(g.gauss(m, s), .08)), q))
    return sorted(L)[int(.0228 * n)]
S = [r for r in rd('table1_pairs_of_stars.csv') if r['m1_from'].startswith('assumed')]; moved = []
for t in S:
    r = A[t['candidate']]; o = min((o for o in G[r['gaia_dr4_id']] if o['solution_type'] == r['orbit_type']), key=lambda o: abs(F(o['period']) - F(r['gaia_period_d']))); v = low(r, o, .9, .18)
    if v < 0.0764: moved.append((t['candidate'], round(v, 4)))
print('stars of table 1 with an assumed mass:', len(S), '| if all had 0.9 +- 0.18 solar masses, companions below the limit of 80 Jupiter masses:', len(moved), moved)
print('RESULT', 'all rows agree' if not bad else '%d rows differ' % bad)
