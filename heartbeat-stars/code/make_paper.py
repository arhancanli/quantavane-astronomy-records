"""make_paper.py : classes, tables, numbers and figures of the paper from the result files. Run analyse.py and extra.py first (again after new results), then pixcheck.py, then this.
-> catalogue.csv, tex/numbers.tex, tex/tab_A.tex, tab_B.tex, tab_C.tex, tab_puls.tex, tex/fig_curves.pdf, tex/fig_physics.pdf"""
import sys, os, json, csv, collections; P0 = os.path.dirname(os.path.abspath(__file__)); H = os.path.dirname(P0); sys.path.insert(0, P0); sys.path.insert(0, H + '/code')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy import stats
import analyse as A, summary as S, hb_test as T
os.makedirs(P0 + '/tex', exist_ok=True); D = json.load(open(P0 + '/stars.json')); X = json.load(open(P0 + '/extra.json')); PX = collections.defaultdict(list); NB = json.load(open(P0 + '/neighbours.json'))
for l in open(P0 + '/pixels.jsonl'): q = json.loads(l); PX[q['id']].append(q)
PM = collections.defaultdict(list)
if os.path.exists(P0 + '/pixels_motion.jsonl'):
    for l in open(P0 + '/pixels_motion.jsonl'): q = json.loads(l); PM[q['id']].append(q)
KEY = {k[1]: (k[0], k[2]) for k in json.load(open(H + '/recheck/key_opened_after_result.json'))}; RC = {r['label']: r for r in csv.DictReader(open(H + '/recheck/result.csv'))}
SB = {r['source_id']: r for r in csv.DictReader(open(H + '/results/simbad.csv'))}
if os.path.exists(P0 + '/simbad_retry.json'):
    import re
    for k, s in json.load(open(P0 + '/simbad_retry.json')).items():
        if isinstance(s, str) and (m := re.search(r'Object (.+?)\s+---\s+(\S+)\s+---', s)): SB[k] = dict(name=m[1].strip(), otype=m[2])
WEAK2 = {'105445918178601984', '235633489388119936', '437181186304310400'}
def pos(sid, PX=PX):
    c = [(q['d'], np.hypot(q['err'], 4.)) for q in PX.get(sid, []) if q['snr'] >= 3 and q['err'] <= 12]
    if not c: return 'UNCLEAR', 0
    off = [d - 21 > 2 * s for d, s in c]
    return ('ON' if any(d <= 21 for d, s in c) and not any(off) else 'OFF' if all(off) else 'UNCLEAR'), len(c)
def neigh(o):
    L = NB.get(o['id'], []); me = o['id']; return [n for n in L if n[4] != me and n[0] <= 21 and not (n[0] < 1.5 and abs(n[1] - o['G']) < .3) and o['pp'] * 1e-6 * 10 ** (.4 * (n[1] - o['G'])) < .5]
K2 = json.load(open(H + '/recheck2/key_opened_after_result.json')); RC2 = {(j := json.loads(l))['label']: j for l in open(H + '/recheck2/result.jsonl')}   # second batch, same frozen program
TRUE2 = {k[1]: RC2[k[0]]['verdict'] for k in K2 if k[2] in ('A/B new', 'C new') and k[0] in RC2}; GV = json.load(open(H + '/results/dr4class.json'))
def second(sid):   # verdict at the TRUE time where there is one; a pulse at another phase contradicts the first program
    m = {'PULSE AT PREDICTED TIME': 'yes', 'UNCLEAR': 'unclear', 'NO PULSE': 'no', 'PULSE AT OTHER PHASE': 'other'}
    if sid in KEY and KEY[sid][1] == 'candidate': v = RC[KEY[sid][0]]['verdict']; return m[v], v
    if sid in TRUE2: return m[TRUE2[sid]], TRUE2[sid]
    if sid in KEY and KEY[sid][1] == 'shifted': v = RC[KEY[sid][0]]['verdict']; return ('yes$^s$' if v == 'PULSE AT OTHER PHASE' else 'unclear' if v == 'UNCLEAR' else 'no'), v
    return '--', None
PUL = {}; IJ = {'2168165633517159424', '1857487323042658816', '5721998733039056896'}   # eclipsing binaries in IJspeert et al. 2021
for o in D:
    e = X[o['id']]; m = e.get('mask'); deep = max([x[1] for x in o['ecl']], default=0); o['edom'] = bool(m and (abs(m['ratio'] - 1) > .3 or abs(m['dw']) > max(30, 3 * o['w_e']) or deep > 10 * o['pp'])); o['deep'] = deep; o['pos'], o['npx'] = pos(o['id']); o['pos1'] = o['pos']; o['redo'] = False
    if o['pos'] != 'ON' and o['id'] in PM and pos(o['id'], PM)[0] == 'ON': o['pos'], o['npx'] = pos(o['id'], PM); o['redo'] = True
    o['nb'] = neigh(o); o['sec2'], _ = second(o['id'])
    y = o['eye']; o['cls'] = '-' if y.startswith('no') else ('C' if o['sec2'] in ('no', 'other') else 'B' if o['edom'] or o['pos'] != 'ON' else 'A') if y[:3] == 'yes' else 'C'
    kn = [k for k in o['known_as'][:1] if k and k not in ('[]', 'none', 'FAILED')] + [k for k in o['known_as'][1:2] if k and k not in ('[]', 'none', 'FAILED')]; o['listed'] = bool(kn) or o['cls0'] == 'B' or o['id'] in IJ
    o['gvar'] = GV.get(o['id'], {}).get('cls', '') not in ('', 'none') and not o['listed']; o['sb2'] = 'SB2' in A.Q[o['id']]['type']
    h = [z for z in (e.get('harm') or []) if z[1] >= 6 and not (o['ecl'] and max(x[1] for x in o['ecl']) > 2e5)]; 
    if h and o['cls'] in 'AB': PUL[o['id']] = h
    o['notes'] = ''.join(c for c, t in (('p', o['id'] in PUL), ('n', bool(o['nb'])), ('v', o['listed']), ('w', o['id'] in WEAK2), ('i', o['c25'] == 'True'), ('e', o['edom']), ('u', o['pos'] == 'UNCLEAR'), ('o', o['pos'] == 'OFF'), ('r', o['redo']), ('f', o['id'] in {'1944804111242580096', '515945217161069312', '1143461757535195392'}), ('d', o['gvar']), ('s', o['sb2']), ('l', o['z'] < 3)) if t)
cnt = collections.Counter(o['cls'] for o in D); AB = [o for o in D if o['cls'] in 'AB']; CA = [o for o in D if o['cls'] == 'A']
def name(o): n = SB.get(o['id'], {}).get('name', ''); return n if n and not n.startswith(('FAILED', 'NOT', 'TIC', 'Gaia')) else ''
def ecl(o): return f"{o['deep']/1000:.1f}" if o['ecl'] else '--'
hd = r"No. & Gaia DR4 source & TIC & $G$ & $T_{\rm eff}$ & $P$ & $T_0$ & $e$ & $\omega_{\rm G}$ & $\omega_{\rm L}$ & $A$ & Ecl. & 2nd & Notes \\ & & & mag & K & d & BTJD & & deg & deg & ppt & ppt & & \\"
def table(L, fn, start=1):
    r = []
    for i, o in enumerate(L): o['no'] = f"{fn}{i+1}"; r.append(f"{fn}{i+1} & {o['id']} & {o['tic']} & {o['G']:.2f} & {o['teff']:.0f} & {o['P']:.4f} & {o['T0']:.2f} & {o['e']:.3f} & {o['w']:.0f} & {o['wl']:.0f} & {o['pp']/1000:.2f} & {ecl(o)} & {o['sec2']} & {o['notes']} \\\\")
    open(f'{P0}/tex/tab_{fn}.tex', 'w').write('\\toprule\n' + hd + '\n\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n' + '\n'.join(r) + '\n')
for c in 'ABC': table(sorted([o for o in D if o['cls'] == c], key=lambda o: o['P']), c)
with open(P0 + '/catalogue.csv', 'w') as f:
    w = csv.writer(f); w.writerow('no,class,gaia_dr4_source_id,tic,name,ra_deg,dec_deg,G,teff_K,period_d,period_gaia_d,period_gaia_err_d,t0_btjd,ecc,ecc_err,omega_gaia_deg,omega_gaia_err_deg,omega_light_deg,omega_diff_deg,K_kms,R1_rsun,M1_msun,tide_peak_to_peak_ppm,tide_at_closest_ppm,tide_expected_ppm,sin2i_light,eclipse_depth_ppm,eclipse_phase,second_program,pixel_position,pixel_sectors,neighbours_21arcsec,pulsation_harmonics,listed_before,sectors_used,score_z,notes'.split(','))
    for o in sorted([o for o in D if o['cls'] in 'ABC'], key=lambda o: (o['cls'], o['P'])): w.writerow([o['no'], o['cls'], o['id'], o['tic'], name(o), o['ra'], o['dec'], o['G'], round(o['teff']), round(o['P'], 6), o['P_gaia'], o['P_e'], round(o['T0'], 4), o['e'], o['e_e'], round(o['w'], 2), round(o['w_e'], 2), round(o['wl'], 1), o['dw'], o['K'], o['R1'], o['M1'], round(o['pp'], 1), round(o['Sp'], 1), o['Sexp'], o['s2i'], round(o['deep']) if o['ecl'] else '', ';'.join(f'{x[0]:.3f}' for x in o['ecl']), o['sec2'].replace('$^s$', ' (shifted copy)').replace('--', 'not in the blind set'), o['pos'], o['npx'], ';'.join(f"{n[4]}:{n[0]}arcsec:G{n[1]}" for n in o['nb']), ';'.join(f'{h[1]:.0f}' for h in PUL.get(o['id'], [])), o['listed'], o['prov'], round(o['z'], 1), o['notes']])
# numbers
fit = lambda x, y: stats.theilslopes(y, x)
AF = [o for o in AB if not o['edom']]   # physics: without the stars ruled by eclipses
a = lambda k, L=AF: np.array([o[k] for o in L], float); ra = a('Sp') / a('Sexp'); q = a('m2') / a('M1'); full = [r for r in A.Q.values()]; fP = np.array([float(r['P']) for r in full]); fe = np.array([float(r['e']) for r in full]); fT = np.array([float(r['teff']) for r in full]); fc = fP * (1 - fe ** 2) ** 1.5; oc = a('P') * (1 - a('e') ** 2) ** 1.5; P01 = np.percentile(fc, 1); hot = a('teff') > 6250
ts = fit(np.log10(a('Sexp')), np.log10(a('Sp'))); tf = fit(np.log10(1 / a('fill')), np.log10(a('Sp') / q)); rho = stats.spearmanr(a('Sexp'), a('Sp')); mw = stats.mannwhitneyu(oc[hot], oc[~hot]) if hot.any() and (~hot).any() else None; pct = np.array([np.mean(fc < x) for x in oc]) * 100
KN, SCR, NEW = [[json.loads(l) for l in open(f'{H}/results/{f}.jsonl')] for f in ('known', 'scramble', 'new')]
def ctl(L): V = [v for r in L if (v := S.verdict(r))]; return len(V), sum(v['ok'] for v in V), sum(v['ok'] and v['wok'] and v['z'] > 2 for v in V)
kc, sc, nc = ctl(KN), ctl(SCR), ctl(NEW); ho = [(float(A.Q[r['id']]['teff']) > 6250, bool((v := S.verdict(r)) and v['ok'] and v['wok'] and v['z'] > 2)) for r in NEW if S.verdict(r)]; hh, hp, ch, cp = sum(a for a, b in ho), sum(a and b for a, b in ho), sum(not a for a, b in ho), sum((not a) and b for a, b in ho); fis = stats.fisher_exact([[hp, hh - hp], [cp, ch - cp]])[1]; top = [max(h, key=lambda z: z[2])[1] for h in PUL.values()]
O = X['_orient']; dw = np.array(O['absdw']); n2 = collections.Counter((KEY[o['id']][1], RC[KEY[o['id']][0]]['verdict']) for o in D if o['id'] in KEY and o['cls'] in 'AB'); n2A = collections.Counter(o['sec2'] for o in AB); pin = [o for o in D if o['cls'] in 'ABC']
N = dict(nPh=len(AF), nA=cnt['A'], nB=cnt['B'], nC=cnt['C'], nAB=len(AB), nNew=sum(not o['listed'] and not o['gvar'] for o in CA), nGvar=sum(o['gvar'] for o in CA), nSB=sum(o['sb2'] for o in AB), nWeakZ=sum(o['z'] < 3 for o in AB), nListed=sum(o['listed'] for o in CA), nEclA=sum(bool(o['ecl']) for o in CA), nEclAB=sum(bool(o['ecl']) for o in AB), nEdom=sum(o['edom'] for o in AB), nUncl=sum(o['pos'] == 'UNCLEAR' for o in AB), nOff=sum(o['pos'] == 'OFF' for o in AB), nPix=sum(o['npx'] > 0 for o in AB), nPixTwo=sum(o['npx'] > 1 for o in AB), medOff=round(float(np.median([q['d'] for o in AB for q in PX[o['id']] if q['snr'] >= 3 and q['err'] <= 12])), 1), nNeigh=sum(bool(o['nb']) for o in AB), nLong=sum(o['P'] > 13 for o in CA), Pmin=round(min(a('P', CA)), 2), Pmax=round(max(a('P', CA)), 1), emin=round(min(a('e', CA)), 2), emax=round(max(a('e', CA)), 2), ampMin=round(min(a('pp', CA)) / 1000, 2), ampMax=round(max(a('pp', CA)) / 1000, 1), nHotA=int((a('teff', CA) > 6250).sum()), ratMed=round(float(np.median(ra)), 2), ratLo=round(float(np.percentile(ra, 16)), 2), ratHi=round(float(np.percentile(ra, 84)), 2), rhoS=round(float(rho[0]), 2), rhoP=f'{rho[1]:.1g}', slopeE=round(ts[0], 2), slopeEl=round(ts[2], 2), slopeEh=round(ts[3], 2), slopeF=round(tf[0], 2), slopeFl=round(tf[2], 2), slopeFh=round(tf[3], 2), Pone=round(float(P01), 2), ocMed=round(float(np.median(oc)), 2), ocMin=round(float(min(oc)), 2), ocMax=round(float(max(oc)), 1), fcMed=round(float(np.median(fc)), 2), pctMed=round(float(np.median(pct)), 1), nBelow=int((oc < P01).sum()), ocHot=round(float(np.median(oc[hot])), 2), ocCool=round(float(np.median(oc[~hot])), 2) if (~hot).any() else 'nan', nHot=int(hot.sum()), nCool=int((~hot).sum()), mwP=f'{mw[1]:.2g}' if mw else 'nan', nPul=len(PUL), nPulA=sum(o['cls'] == 'A' for o in AB if o['id'] in PUL), falseN=X['_harm_false'][0], falseTot=X['_harm_false'][1], orOK=O['big30'], orN=O['big'], orMad=round(1.4826 * float(np.median(np.abs(dw))), 1), secYes=n2A['yes'], secShift=n2A['yes$^s$'], secUn=n2A['unclear'], secNone=n2A['--'], nTested=X['_new'][0], nData=X['_new'][1], nOrb=X['_sample']['orbits'], nGood=X['_sample']['good'], nUnl=X['_sample']['unlisted100'], minS=round(X['_sample']['minS']), kN=kc[0], kP=kc[1], kF=kc[2], sN=sc[0], sP=sc[1], sF=sc[2], tF=nc[2], tP=nc[1], nHT=hh, nHP=hp, nCT=ch, nCP=cp, fis=f'{fis:.1g}', nMed=round(float(np.median(top))), nLo=round(min(top)), nHi=round(max(top)), nRedo=sum(o['redo'] for o in AB), nOnFirst=sum(o['pos1'] == 'ON' for o in AB), nWeak=sum(o['id'] in WEAK2 for o in CA), dphi=round(float(np.median([float(A.Q[r['id']]['dphi']) for r in NEW])), 3), secAll=sum(o['sec2'] != '--' for o in AB), nSBtwo=sum(o['type'].find('SB2') >= 0 for o in AB), nInC=sum(o['c25'] == 'True' for o in CA))
W = dict(zip('0123456789', 'zero one two three four five six seven eight nine'.split())); open(P0 + '/tex/numbers.tex', 'w').write('\n'.join('\\newcommand{\\N%s}{%s}' % (k, f'{v:,}'.replace(',', '{,}') if isinstance(v, int) else str(v).replace('e-0', r'\times10^{-').replace('e-', r'\times10^{-') + ('}' if 'e-' in str(v) else '')) for k, v in N.items()) + '\n'); json.dump(N, open(P0 + '/numbers.json', 'w'), indent=0)
no = {o['id']: o for o in D}; r = []
open(P0 + '/tex/numbers.tex', 'a').write('\\newcommand{\\NnoSeven}{%s}\\newcommand{\\NnoBeat}{%s}\n' % (no['5597873220428531072'].get('no', '?'), no['3052008162887237376'].get('no', '?')))
for k, h in sorted(PUL.items(), key=lambda z: no[z[0]]['P']): o = no[k]; r += [f"{o['no'] if i == 0 else ''} & {k if i == 0 else ''} & {'%.3f' % o['P'] if i == 0 else ''} & {z[1]:.0f} & {z[1]/o['P']:.4f} & {z[2]} & {z[0]:.0f} & {z[3]:.2f} & {z[4]} \\\\" for i, z in enumerate(sorted(h, key=lambda z: z[1]))]
open(P0 + '/tex/tab_puls.tex', 'w').write('\n'.join(r) + '\n')
# figures
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'cm', 'pdf.fonttype': 42}); pick = '6100828008325580160 490630267595062272 2216766040331785088 494598817380822016 5597873220428531072 3029871695290067328 1944804111242580096 337018627654299136 1808373856612878464 2203762361132796800 2196466105043681152 5532431761495110528'.split(); inA = {o['id'] for o in CA}; pick = [p for p in pick if p in inA]; pick += [o['id'] for o in sorted(CA, key=lambda o: -o['z']) if o['id'] not in pick and not o['ecl']][:12 - len(pick)]; pick.sort(key=lambda k: no[k]['P'])
import glob; R = {}
for f in [H + '/results/new.jsonl'] + sorted(glob.glob(H + '/results/full/*.jsonl')): R.update({(j := json.loads(l))['id']: j for l in open(f)})
S.Q.update(A.Q); fig, ax = plt.subplots(4, 3, figsize=(7.2, 8.4))
for s, x in zip(pick, ax.flat):
    o = no[s]; t, ph, g, m, sec, seg, F, fl, tide, c = A.fold(R[s], S.verdict(R[s])); y = (g + m) * 1e3; x.plot(ph, y, '.', c='.72', ms=1.2, rasterized=True); b = np.linspace(-.5, .5, 101); i = np.digitize(ph, b) - 1; z = np.array([np.median(y[i == j]) if (i == j).sum() > 2 else np.nan for j in range(100)]); x.plot(b[:-1] + .005, z, 'k.', ms=2.6); x.plot(F.ph, fl * 1e3, '-', c='#c0392b', lw=1); l, h = np.nanpercentile(np.r_[z, fl * 1e3], [0, 100]); x.set_ylim(l - .25 * (h - l), h + .25 * (h - l)); x.set_xlim(-.5, .5); x.axvline(0, c='#2c5f9e', lw=.5, ls=':'); x.set_title(f"{o['no']}  TIC {o['tic']}\n$P$ = {o['P']:.2f} d, $e$ = {o['e']:.2f}", fontsize=7.5)
[x.set_xlabel('orbital phase from closest approach') for x in ax[-1]]; [x.set_ylabel('brightness change (ppt)') for x in ax[:, 0]]; plt.tight_layout(h_pad=.6, w_pad=.5); plt.savefig(P0 + '/tex/fig_curves.pdf', dpi=250); plt.close()
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.75)); cA, cB = '#2c5f9e', '#e08a1e'; B_ = [o for o in D if o['cls'] == 'B']; x = ax[0]
for L, c, mk, lb in ((CA, cA, 'o', 'class A'), (B_, cB, 's', 'class B')): x.loglog(a('Sexp', L) / 1e3, a('Sp', L) / 1e3, mk, c=c, ms=3.2, mew=0, alpha=.85, label=lb)
g = np.array([1, 500.]); x.plot(g, g, 'k-', lw=.7); x.plot(g, g * N['ratMed'], 'k:', lw=.8); x.set_xlim(1, 300); x.set_ylim(.2, 300); x.set_xlabel('expected tide at closest approach (ppt)'); x.set_ylabel('measured tide at closest approach (ppt)'); x.legend(fontsize=6.5, frameon=False, loc='upper left')
x = ax[1]; x.semilogx(fP, fe, '.', c='.8', ms=.8, rasterized=True, zorder=0); x.plot(a('P', CA), a('e', CA), 'o', c=cA, ms=3.2, mew=0); x.plot(a('P', B_), a('e', B_), 's', c=cB, ms=3.2, mew=0); pp = np.logspace(0, np.log10(40), 200); x.plot(pp, np.sqrt(np.clip(1 - (P01 / pp) ** (2 / 3), 0, 1)), 'k-', lw=.8); x.set_xlim(1, 41); x.set_ylim(.22, 1); x.set_xticks([1, 3, 10, 30]); x.set_xticklabels(['1', '3', '10', '30']); x.set_xlabel('period (d)'); x.set_ylabel('eccentricity')
x = ax[2]; x.hist(dw, np.arange(-90, 91, 10), color=cA, alpha=.85); x.axvspan(-30, 30, color='.9', zorder=0); x.axhline(len(dw) / 18, c='k', lw=.8, ls='--'); x.set_xlim(-90, 90); x.set_xticks([-90, -45, 0, 45, 90]); x.set_xlabel('orientation, light minus Gaia (deg)'); x.set_ylabel('stars'); plt.tight_layout(w_pad=.6); plt.savefig(P0 + '/tex/fig_physics.pdf', dpi=250)
print('RESULT', dict(cnt)); print(N); print('B:', [(o['no'], o['id'][:8], o['notes'], [(q['d'], q['dimg'], q['err'], q['snr']) for q in PX[o['id']]], [(q['d'], q['dimg'], q['err'], q['snr']) for q in PM.get(o['id'], [])]) for o in D if o['cls'] == 'B']); print('neigh:', [(o['no'], o['notes'], [(n[0], n[1] - o['G']) for n in o['nb']]) for o in AB if o['nb']][:12]); print('pulse', {no[k]['no']: [z[1] for z in h] for k, h in PUL.items()}); print('second not yes', [(o['no'], o['id'], o['sec2']) for o in AB if o['sec2'] in ('unclear', 'no')]); print('cone missing', [o['id'] for o in D if o['id'] not in NB])
