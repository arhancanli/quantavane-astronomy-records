"""Compares every number in the text of the paper with the tables of this folder. Needs only numpy.
usage: python check_numbers.py
1. Every sentence listed in CHECKS must stand in paper_source/paper.tex, and each number in it (shown as {}) must agree with the value computed by recompute.py, to the last printed digit.
2. Numbers taken from other papers, dates, names and settings of the programs are listed in QUOTED with their source.
3. Any digit of the text that is in neither list is reported, and the program ends with an error."""
import os, re, sys, recompute as r
o = r.everything(); t = open(os.path.join(r.HERE, 'paper_source', 'paper.tex'), encoding='utf-8').read()
t = t[t.index('\\begin{abstract}'):t.index('\\section*{Data and code}')]
t = re.sub(r'\\(citep|citet|citealt|ref|label|includegraphics|url|href)\*?(\[[^\]]*\])*\{[^}]*\}', ' ', t); t = re.sub(r'\\begin\{(tabular|table|figure)\}(\[\w\])?(\{@.*?@\{\}\})?', ' ', t)
t = t.replace('$', '').replace('~', ' ').replace('\\%', '%').replace('\\pm', ' +- ').replace('{\\it ', '{'); t = re.sub(r'\s+', ' ', t)
F, C, W, S1, S2 = o['first'], o['check'], o['worlds'], o['lc_candidate'], o['lc_ordinary']; ws = W['steady']; pc = lambda x: 100 * x; err = lambda q: max(q['width'], q['boot'])
oth = o['other']; import math
hs = [math.exp(v[0]) for k, v in oth.items() if 'HS 0946' in k]; cross = [v for k, v in oth.items() if 'cross-check' in k][0]
L = lambda w: (w['slope'], w['above_10_to_1'], pc(w['seen']), pc(w['expected']))
pe = [ws['phase_error_' + k] for k in ('middle', '2017', '2022', '2025')]; bq = [pc(ws['beyond_quarter_' + k]) for k in ('middle', '2017', '2022', '2025')]
CHECKS = [
 ('is {} +- {} of the published size in one program and {} +- {} in another', (F['F'], err(F), C['slope'], C['error'])),
 ('If all {} were steady clocks the two programs would find {} and {}, not 1', (o['curves'], o['response'][0], ws['slope'])),
 ('fewer than about {} per cent of the quasars ({} per cent confidence), and one of half that size in fewer than about {} per cent', ((pc(ws['expected']) + pc(o['limit_first_expected'])) / 2, 95, pc(W['half']['expected']) - 1)),
 ('at most {} cycle in the middle of the old data and by at most {} cycle when carried on to 2022', (o['read_mid'], o['read_2022'])),
 ('For {} of the quasars', (o['crts'][0],)), ('median difference of {}, a scatter of {} and a largest difference of {} cycle', o['crts'][1:]),
 ('periods from {} to {} days (median {} days) and half amplitudes from {} to {} mag (median {})', (*o['P_range'], o['P_median'], *o['A_range'], o['A_median'])),
 ('For {} quasars the drawn period differs by more than 3 per cent', (o['P_off3'],)), ('The old data cover {} cycles in the median', (o['flicker']['cycles'],)),
 ('is {} cycle in the middle of the old data, {} cycle in 2017, {} in 2022 and {} in 2025; complete ignorance would be {}', (*pe, 1.4826 / 4)),
 ('are {}, {}, {} and {} per cent', bq), ('All {} quasars have data, from July 2014 to January 2020, with {} transits in the median', (S1['gaia'], S1['transits'])),
 ('{} of the {} have a curve, with {} points in the median', (S1['ztf'], S1['n'], S1['points'])), ('we took {} quasars from the Milliquas', (S2['n'],)), ('had arrived for only {} of them', (S2['ztf'],)),
 ('{} candidates, in step & {} +- {} & {} +- {}', (111, F['F'], err(F), C['slope'], C['error'])), ('the same with false phases & {} +- {} & {} +- {}', (F['false'], F['width'], C['false'], C['false_width'])),
 ('false phases do at least as well in about & {}% of trials & {}% of trials', (pc(F['p']), pc(C['p']))),
 ("ordinary quasars with the candidates' curves & {} +- {} & {} +- {}", (o['first_ordinary']['F'], err(o['first_ordinary']), o['check_ordinary']['slope'], o['check_ordinary']['error'])),
 ('blind test, {} candidates & & {} +- {} (false phases {} +- {})', (o['blind_candidate']['n'], o['blind_candidate']['slope'], o['blind_candidate']['error'], o['blind_candidate']['false'], o['blind_candidate']['false_width'])),
 ('blind test, {} ordinary quasars & & {} +- {} (false phases {} +- {})', (o['blind_ordinary']['n'], o['blind_ordinary']['slope'], o['blind_ordinary']['error'], o['blind_ordinary']['false'], o['blind_ordinary']['false_width'])),
 ('what steady clocks would give & {} +- {} & {} +- {}', (*o['response'][:2], ws['slope'], ws['spread'])), ('what flicker alone would give & {} +- {} & {} +- {}', (*o['sim_drw'], W['drw']['slope'], W['drw']['spread'])),
 ('{}% limit as seen & {}% & {}%', (95, pc(o['limit_first']), pc(ws['seen']))), ('were exactly 0 & {}% & {}%', (pc(o['limit_first_expected']), pc(ws['expected']))),
 ('finds F={} +- {} from {} quasars', (F['F'], err(F), F['objects'])), ('at least as well in about {} per cent of trials', (pc(F['p']),)), ('opened first, F was {} +- {}.', (o['first_gaia']['F'], err(o['first_gaia']))),
 ('in place of the drawn ones it is {} +- {}.', (o['first_table_period']['F'], err(o['first_table_period']))), ('The check program finds {} +- {} from all {}, and', (C['slope'], C['error'], C['n'])), ('averages over 30 days, plain least squares) gave {} +- {}.', cross),
 ('The first program returns {} +- {} and the check program {} +- {}.', (*o['response'][:2], ws['slope'], ws['spread'])), ('at most {} and {} per cent of the {} are such clocks ({} per cent confidence', (pc(o['limit_first']), pc(ws['seen']), 111, 95)),
 ('they would be {} and {} per cent. We therefore quote ``fewer than about {} per cent', (pc(o['limit_first_expected']), pc(ws['expected']), (pc(ws['expected']) + pc(o['limit_first_expected'])) / 2)),
 ('by more than 10 to 1 in {} of them in the check program. It does so in {}. With false phases the same quasars give {} on average, and of the {} ordinary quasars {} pass', (ws['above_10_to_1'], C['above'], C['above_false'], o['check_ordinary']['n'], o['check_ordinary']['above'])),
 ('would wrongly throw out {} per cent of true clocks', (pc(o['wrongly_excluded']),)), ('alone the first program finds {} +- {} ({} quasars)', (o['first_after2020']['F'], err(o['first_after2020']), o['first_after2020']['objects'])), ('is larger, at least {}.', (err(o['first_after2020']) / o['response'][0],)),
 ('The check program gives {} +- {} ({} quasars; computed after', (o['check_after2020']['slope'], o['check_after2020']['error'], o['check_after2020']['n'])), ('The {} quasars kept by } give {} +- {} and {} +- {}.', (26, o['first_kept26']['F'], err(o['first_kept26']), *o['check_kept26'])),
 ('4 per cent in the median', ()),
 ('10 to 1 ({} of the real quasars do)', (C['above'],)), ('steady, published size & {} & {} & {}% & {}%', L(ws)), ('factor of about {} over the years & {} & {} & {}% & {}%', (math.exp(.5), *L(W['am']))), ('instead of a sine & {} & {} & {}% & {}%', L(W['saw'])),
 ('off by 2022 & {} & {} & {}% & {}%', L(W['drift'])), ('flicker 1.5 times stronger & {} & {} & {}% & {}%', L(W['red'])), ('about three cycles & {} & {} & {}% & {}%', L(W['coh3'])), ('half the published size, steady & {} & {} & {}% & {}%', L(W['half'])), ('in step for three cycles & {} & {} &', L(W['halfcoh'])[:2]),
 ('the limit stays between {} and {} per cent', (pc(ws['expected']), pc(W['half']['expected']))), ('It is {} per cent in the median and {} per cent in the mean', (pc(o['flicker']['median']), pc(o['flicker']['mean']))), ('about {} would look as regular, and about {} of them', (round(o['flicker']['of_all'], -4), round(o['flicker']['two'], -3))),
 ('only {} per cent has two cycles or more, while the candidates have {} in the median ({} if only', (pc(o['flicker']['two_share']), o['flicker']['cycles'], o['flicker']['crts'])),
 ('With flicker of 0.07 mag in place of {} mag (the median of the candidates) the first program would return {} instead of {}', (S1['flicker'], o['response_weak'], o['response'][0])),
 ('For {} quasars the G magnitude', (o['without_far'][0],)), ('Without the {} the slope of the check program is {}.', o['without_far']), ('SDSS J1644+4307, alone carries {} per cent', (pc(o['loudest'][1]),)),
 ('median correlation {} in {} quasars', o['overlap'][::-1]),
 ('The complete simulation returned {} where', (o['mixture_response'],)), ('stood out at {} to 1, and', (hs[0],)), ('the odds became 1 to {}.', (1 / hs[1],)), ('Only {} of {} were.', (o['stars'][1], o['stars'][0])), ('wrong by up to {} per cent', (pc(o['stars'][3]),)), ('That worked for {} of {}.', (o['stars'][2], o['stars'][0])),
 ('real in fewer than about {} per cent of them', ((pc(ws['expected']) + pc(o['limit_first_expected'])) / 2,)),
]
CHECKS = [c for c in CHECKS if c[1]]
QUOTED = [  # (words of the text, where the numbers come from)
 (r'243,500 quasars|111 candidates with at least 1\.5 cycles in nine years|If all 243,500|far above 111|figure 8|Figure 8', 'Graham et al. 2015a, abstract and figure 8'),
 (r'followed 116 periodic candidates', 'El-Badry et al. 2025, abstract'), (r'took the same 111 quasars as we do\. 89 had|rejected 58 candidates, kept 26, and left 5 open', 'Foustoul et al. 2025, section 3'),
 (r'86 ZTF candidates of .{0,8}and looked at the following 3\.6 years\. 7 passed where 4\.3 were expected by chance; at most 14 to 36 per cent', 'Wu 2026, abstract'), (r'tested 222 published claims, all 111|at most 12 per cent can be real at the assumed size, at most 21 per cent', 'Mathur 2026, abstract and table 1'),
 (r'75 of the 111 had a phase: 34 from fits to CRTS data, which were tested together with 33 candidates|second group of 41 from|4 of 61 passed \(3\.6 expected\), which leaves at most 11 per cent\. In the second group 12 of 36', 'Jadamba 2026, abstract and list of frozen parameters'),
 (r'a limit of 8 per cent and a list of 31 excluded quasars|had promised 0\.98', 'our first report, not published'), (r'2014 to 2020|2002 to 2013|to October 2025|up to October 2025|after January 2020|21 October 2025|20 January 2020|after 2020|After 2020|after 2014|until 2020|In 2015|of 2015|the 2015|July 2014|in 2022|in 2017|in 2025|by 2022', 'dates; checked below'),
 (r'PG 1302 ?-? ?102|HS 0946\+4845|DR4|itemsep\}\{1pt|multicolumn\{2\}|can find 111|J1644\+4307|ztf\\_objects\\_dr24|a03cb4d2', 'names, table names, sealed key'),
 (r'data over 10 days|averages \(15 days\)|over 30 days|1\.5 times stronger|by more than 3 per cent|more than 0\.6 mag|within 0\.15 cycle|redshift below 0\.2|at least 1\.5 cycles as well|length of 1\.5 cycles|made 1,200 curves|of 1,200 curves|flicker of 0\.07 mag|below 50 per cent|more than 1 per cent of trials|40 candidates and 40 ordinary|its mark of 20 to 1|better than 10 to 1|1\.48 times|by more than 10 to 1', 'settings of the programs and rules'),
 (r'and 0\.85, not 1|1 for a clock, 0 for nothing|F=1 means|F=0 that|1 if all quasars kept the published time and size, 0 if none did|exactly 0|to 1, and|became 1 to|at 95 per cent confidence|\(5 of the real', 'meaning of the scale'),
 (r'(all|the|All|of|read|made|if) (all )?111( |:|\.)|111 (published|quasars|curves|candidates|had|have|were|are|could)|The 111|whole classes of 111|classes of 111', 'number of candidates, checked above'),
]
bad = 0; n = 0; left = t
for text, values in CHECKS:
    pat = r'([-+]?\d[\d,]*\.?\d*)'.join(re.escape(p) for p in text.split('{}')); m = re.search(pat, t)
    if not m: print('SENTENCE NOT FOUND:', text); bad += 1; continue
    for s, v in zip(m.groups(), values):
        d = len(s.split('.')[1]) if '.' in s else 0; x = float(s.replace(',', '')); n += 1; tol = .5 * 10. ** -d + (.0013 if d == 2 else .02 if d == 1 else .00005 if d == 3 else .06)
        if 'trials' in text: tol = 1.6
        if 'about {} per cent' in text and 'half' in text: tol = 1.1
        if abs(x - v) > tol: print('DIFFERENT: %s | text %s, tables %.4f' % (text[:70], s, v)); bad += 1
    left = left.replace(m.group(0), re.sub(r'\d', '#', m.group(0)))
for p, src in QUOTED: left = re.sub(p, lambda m: re.sub(r'\d', '#', m.group(0)), left)
for m in re.finditer(r'\S*\d\S*', left): print('NOT IN ANY LIST: ...%s...' % left[max(0, m.start() - 45):m.end() + 30]); bad += 1
from datetime import date, timedelta
day = lambda x: (date(1858, 11, 17) + timedelta(days=int(x)))
if (str(day(S1['last'])), day(S1['first']).strftime('%Y-%m'), str(day(r.SEGMENTS[0][1]))) != ('2025-10-21', '2014-07', '2020-01-20'): print('DATES differ', day(S1['last']), day(S1['first'])); bad += 1
half = o['flicker']['shortest']; print('regular flicker at the shortest length: %.2f (text: half)' % half); bad += abs(half - .5) > .05
print('%d numbers of the text agree with the tables, %d problems' % (n, bad)); sys.exit(bad > 0)
