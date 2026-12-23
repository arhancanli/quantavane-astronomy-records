"""Makes tables 1 to 4 and numbers.json from input/candidates_360.csv, input/gaia_dr4_orbits.csv and input/blind_test.csv.
Run: python3 make_tables.py   (Python 3, no other packages needed)"""
import csv, json, os, collections
H = os.path.dirname(os.path.abspath(__file__)); F = lambda x: float(x) if x not in ('', None) else None
R = list(csv.DictReader(open(os.path.join(H, 'input', 'candidates_360.csv')))); assert len(R) == 360
LIMIT = 0.0764   # 80 Jupiter masses in solar masses
O = collections.defaultdict(list)
for o in csv.DictReader(open(os.path.join(H, 'input', 'gaia_dr4_orbits.csv'))): O[o['source_id']].append(o)
def m1_from(r):      # the program took exactly 1.3 +- 0.3 for evolved stars and 1.1 +- 0.3 without a good parallax or colour; all other masses are from the table
    return {'1.3': 'assumed, evolved star', '1.1': 'assumed, no good parallax or colour'}.get(r['m1_sun'], 'main-sequence table')
def other_orbit(r):  # period of another DR4 solution of the star, above five sigma and not the period of the dips, its half or its double
    for o in O[r['gaia_dr4_id']]:
        q = max([F(o[k]) / F(o[k + '_error']) for k in ('semi_amplitude_primary', 'semi_major_axis') if F(o[k]) and F(o[k + '_error'])] or [0]); x = F(o['period']) / F(r['period_d'])
        if q >= 5 and min(abs(x - 1), abs(x - 2), abs(x - .5)) > .02: return F(o['period'])
def marginal(r): return m1_from(r) != 'main-sequence table' and LIMIT < F(r['m2_low_sun']) < 1.03 * LIMIT
ORDER = {'KOI': 0, 'K2': 1, 'TOI': 2, 'CTOI': 3}
R.sort(key=lambda r: (ORDER[r['list']], float(''.join(ch for ch in r['candidate'] if ch.isdigit() or ch == '.'))))
REASON = {'T-DIFF': 'period agrees, time does not: the dip is %s cycles (error %s) from the nearest allowed conjunction',
          'PERIOD-ONLY': 'period agrees, but the time cannot be tested: its error is %.2f cycles',
          'P-DIFF': 'not testable by the rule: the listed error of the period is larger than 1 percent of the period'}
HAND = {'CTOI-2040889915.01': 'the orbit belongs to a star 2.5 arcsec from the listed one, of similar brightness; period and time agree with that neighbour, so the dip is probably an eclipse there (noted by Tarrants in 2023)',
        'CTOI-734505586.01': 'the orbit belongs to a star of magnitude G = 10.0, 2.5 arcsec from the listed place, which VSX and Prsa et al. (2022) list as an eclipsing binary with this period',
        'EPIC 211606790.01': 'the star is 0.61 mag brighter in Gaia than in the K2 list, just over the limit of 0.6; position, period and time agree, so it is probably a pair as well, but the rule was fixed before',
        'K05833.01': 'dip far too shallow for the companion in front, and 1.6 times longer than a grazing eclipse can last; Ake (2026) explains it as the companion hidden behind the star',
        'EPIC 206439513.01': 'the listed dip lasts 2.7 times longer than even a central eclipse by this companion'}
def table(r):
    if r['offset_counted_from'] == 'opposite': return 3
    if r['rule_verdict'] not in ('STAR', 'SUBSTELLAR'): return 4
    d, g, c = F(r['duration_h']), F(r['grazing_duration_h']), F(r['central_duration_h'])
    if r['very_shallow'] == 'yes' and d and d > 1.5 * g: return 4
    if d and c and d > 1.5 * c: return 4
    return 1 if r['rule_verdict'] == 'STAR' else 2
def remark(r, t):
    m = []; ds, full = F(r['depth_corrected_ppm']), F(r['full_eclipse_depth_ppm'])
    if t == 4:
        n = r['candidate']
        if HAND.get(n): return HAND[n]
        s = REASON[r['rule_verdict']]; o, e = F(r['time_offset_cycles']), F(r['time_offset_error_cycles'])
        return s % ('%.3f' % abs(o), '%.3f' % e) if r['rule_verdict'] == 'T-DIFF' else s % e if '%' in s and r['rule_verdict'] == 'PERIOD-ONLY' else s
    if t == 3:
        if r['light_test'] == 'fails': m.append('the companion gives too little light for this dip: %.2f percent is needed, %.2f percent is the most it can give' % (ds / 1e4, 100 * F(r['companion_light_share'])))
        elif r['light_test'] == 'passes': m.append('the light of the companion is enough for this dip')
        else: m.append('no depth listed, light not tested')
    if r['very_shallow'] == 'yes' and t != 3:
        s = 'dip only %.1f percent of a full eclipse, so the companion can only graze the star' % (100 * ds / full)
        s += '; listed duration %.1f h, longest possible for such a grazing eclipse %.1f h' % (F(r['duration_h']), F(r['grazing_duration_h'])) if r['duration_h'] else '; no duration listed, not tested'
        m.append(s)
    if t == 1 and marginal(r): m.append('lower limit of the companion mass less than 3 percent above 80 Jupiter masses, and the mass of the star is assumed: a brown dwarf is not safely excluded')
    if other_orbit(r): m.append('another DR4 solution of this star has a period of %.4g d, not that of the dips' % other_orbit(r))
    if r['depth_ppm'] and F(r['depth_ppm']) > 850000: m.append('listed depth above 85 percent is an error in the list')
    if r['same_star_as']: m.append('same star as ' + r['same_star_as'])
    if t != 3 and r['others_say_behind']: m.append('companion behind the star at the dip according to ' + r['others_say_behind'])
    if r['candidate'] == 'TOI-2137.01': m.append('ground-based spectra put the companion in front')
    if r['star_within_4arcsec'] == 'yes': m.append('another star within 4 arcsec')
    elif r['other_star_bright_enough'] == 'yes': m.append('another star in the aperture is bright enough to make the dip')
    return '; '.join(m)
T = collections.defaultdict(list)
for r in R:
    r['light_test'] = ''; r['m1_from'] = m1_from(r)
    if r['offset_counted_from'] == 'opposite' and r['companion_light_share']: r['light_test'] = 'passes' if F(r['depth_corrected_ppm']) / 1e6 < 1.3 * F(r['companion_light_share']) else 'fails'
    t = table(r); r['remark'] = remark(r, t); T[t].append(r)
BASE = 'candidate list star tic same_star_as disposition ra_deg dec_deg gaia_dr4_id period_d epoch_bjd gaia_period_d gaia_period_error_d orbit_type time_offset_cycles time_offset_error_cycles m1_sun m1_from m2_sun m2_low_sun m2_high_sun'.split()
END = 'spectra_remark other_star_bright_enough star_within_4arcsec earlier_knowledge earlier_source gaia_dr3_orbit_same_period december_2026_lists remark'.split()
COL = {1: BASE + 'direction_known_from depth_ppm depth_corrected_ppm full_eclipse_depth_ppm duration_h grazing_duration_h very_shallow'.split() + END,
       3: BASE + 'depth_ppm depth_corrected_ppm companion_light_share light_test'.split() + END, 4: ['candidate', 'list', 'star', 'disposition', 'ra_deg', 'dec_deg', 'gaia_dr4_id', 'period_d', 'gaia_period_d', 'orbit_type', 'time_offset_cycles', 'time_offset_error_cycles', 'earlier_knowledge', 'earlier_source', 'december_2026_lists', 'remark']}
COL[2] = COL[1]; NAME = {1: 'table1_pairs_of_stars.csv', 2: 'table2_star_or_brown_dwarf.csv', 3: 'table3_opposite_conjunction.csv', 4: 'table4_left_out.csv'}
for t in (1, 2, 3, 4):
    with open(os.path.join(H, NAME[t]), 'w', newline='') as f: w = csv.DictWriter(f, COL[t], extrasaction='ignore'); w.writeheader(); w.writerows(T[t])
C = collections.Counter; stars = lambda L: len({r['gaia_dr4_id'] for r in L}); N = {}
for t in (1, 2, 3, 4):
    L = T[t]; N['table%d' % t] = dict(rows=len(L), stars=stars(L), lists=C(r['list'] for r in L), earlier=C(r['earlier_knowledge'] for r in L), direction=C(r['direction_known_from'] for r in L), spectra=C(r['spectra_remark'] or 'none' for r in L), spectra_stars=len({r['gaia_dr4_id'] for r in L if r['spectra_remark']}),
        ambiguous=sum(r['disposition'] == 'APC' for r in L), dr3_same_period=sum(r['gaia_dr3_orbit_same_period'] == 'yes' for r in L), notes_with_dr4=sum(r['note_quotes_dr4'] == 'yes' for r in L), tarrants=sum('Tarrants & Mendes' in r['earlier_source'] for r in L), other_star=sum(r['other_star_bright_enough'] == 'yes' for r in L), within4=sum(r['star_within_4arcsec'] == 'yes' for r in L),
        very_shallow=sum(r['very_shallow'] == 'yes' for r in L), no_depth=sum(not r['depth_ppm'] for r in L), light=C(r['light_test'] for r in L), verdicts=C(r['rule_verdict'] for r in L), own_fit_positive=sum(r['direction_known_from'] in ('own fit', 'both') for r in L))
L = [r for r in T[1] if r['earlier_knowledge'] == 'nothing found']; N['nothing_found'] = dict(rows=len(L), stars=stars(L), lists=C(r['list'] for r in L), direction=C(r['direction_known_from'] for r in L), other_star=sum(r['other_star_bright_enough'] == 'yes' for r in L), names=[r['candidate'] for r in L])
N['star_mass'] = {t: C(m1_from(r) for r in T[t]) for t in (1, 2, 3)}; N['error_not_listed'] = {t: dict(period=sum(not r['period_error_d'] for r in T[t]), epoch=sum(not r['epoch_error_d'] for r in T[t])) for t in (1, 2, 3)}; N['several_solutions'] = sum(len(v) > 1 for v in O.values()); N['other_orbit'] = {r['candidate']: other_orbit(r) for r in T[1] if other_orbit(r)}; N['marginal'] = [r['candidate'] for r in T[1] if marginal(r)]
N['not_known_direction'] = [r['candidate'] for r in T[1] if r['direction_known_from'] == 'not known']; N['others_say_behind'] = [r['candidate'] for r in T[1] if r['others_say_behind']]; N['light_fails'] = [r['candidate'] for r in T[3] if r['light_test'] == 'fails']; N['pairs_same_star'] = sorted({tuple(sorted((r['candidate'], r['same_star_as']))) for r in T[1] if r['same_star_as']})
N['december'] = {t: dict(any=sum(bool(r['december_2026_lists']) for r in T[t]), by_list=C(r['list'] for r in T[t] if not r['december_2026_lists']), names=C(x for r in T[t] for x in r['december_2026_lists'].split('; ') if x), stinga_time=C(r['stinga_time'] or 'not in that list' for r in T[t]), stinga_or_daniel=sum('Stinga' in r['december_2026_lists'] or 'Daniel' in r['december_2026_lists'] for r in T[t]), toi_not_in_either=[r['candidate'] for r in T[t] if r['list'] == 'TOI' and 'Stinga' not in r['december_2026_lists'] and 'Daniel' not in r['december_2026_lists']]) for t in T}
L = [r for r in T[1] if not r['december_2026_lists']]; N['not_in_december_lists'] = dict(rows=len(L), stars=stars(L), lists=C(r['list'] for r in L), earlier=C(r['earlier_knowledge'] for r in L))
N['earlier_by_list'] = {l: C(r['earlier_knowledge'] for r in T[1] if r['list'] == l) for l in ORDER}
N['all'] = dict(rows=360, stars=stars(R), other_star=sum(r['other_star_bright_enough'] == 'yes' for r in R), within4=sum(r['star_within_4arcsec'] == 'yes' for r in R), dr3_same_period=sum(r['gaia_dr3_orbit_same_period'] == 'yes' for r in R), tarrants=sum('Tarrants & Mendes' in r['earlier_source'] for r in R), notes_with_dr4=sum(r['note_quotes_dr4'] == 'yes' for r in R), frozen_rule=C(r['rule_verdict'] for r in R), removed_by_velocity=sum(r['conflict_velocity'] == 'yes' for r in R))
B = list(csv.DictReader(open(os.path.join(H, 'input', 'blind_test.csv')))); N['blind'] = {k: C(b['verdict'] for b in B if b['kind'] == k) for k in ('candidate', 'period decoy', 'time decoy', 'confirmed planet')}
json.dump(N, open(os.path.join(H, 'numbers.json'), 'w'), indent=1)
for k, v in N.items(): print(k, json.dumps(v)[:900])
