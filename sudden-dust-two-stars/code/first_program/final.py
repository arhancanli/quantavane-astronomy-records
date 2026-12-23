import json,csv; D='collisions/'; C=json.load(open(D+'data/cands.json')); X=json.load(open(D+'data/cent.json')); P=json.load(open(D+'data/prior.json'))
M={'J195819':('A','image: new light 0.14 arcsec from the star in W2; visible light up 0.6 % and then 3 % in the same months; not in any list read','the extra light could belong to an unseen source inside 0.3 arcsec; W1 position good to 0.5 arcsec only'),
'J085453':('A','image: 0.17 arcsec from the star in W2, no other Gaia star to G 19.5 within 10 arcsec; visible light jumped 8 % between 2018.39 and 2018.49','VSX lists the star as a rotating variable (from Gaia DR3, range 0.02 mag); no spectrum; 8 % visible jump may be a stellar outburst of an unseen companion rather than dust debris'),
'J184714':('B','image: 0.09 arcsec from the star in W2, neighbour G 15.1 at 4.4 arcsec excluded','known rotating variable ASASSN-V J184714.15+193959.5 (visible light varies by 4 %), Gaia RUWE 1.63: close companion or youth likely'),
'J201112':('B','position shift 0.05 arcsec: light is on the star; repeated ups and downs','listed as RS CVn type in VSX; above the main sequence, red, in Cygnus: probably a young star with a disc'),
'J144351':('known','published: Daintith, Zenodo 23907718 (2 Nov 2026)',''),'J183306':('known','published: Kadar, Zenodo 24780128 (4 Dec 2026): total occultation 2017, then 4.6 micron rise',''),'J063105':('known','published: Flink, Zenodo 25563219 (star C)',''),'J180514':('known','published: Flink, Zenodo 25562509 (SB-IR1)',''),'J081523':('known','ASASSN-21qj, found again blind in the sky scan',''),
'J202305':('out','image: new light 3.3 arcsec from the star, near a faint galaxy listed by Gaia','an active galaxy behind'),'J112355':('out','image: new light 3.4 arcsec away, on the G 16.2 star 5339159543188669952','that star is worth its own look'),'J085450':('out','image: new light on the G 15.4 star 5330386883469574144, 1.9 arcsec away','that star is worth its own look'),'J052817':('out','position shift: light 2.7 arcsec away','LMC field'),'J201701':('out','position shift: light 4.9 arcsec away',''),'J153406':('out','image and shift: light 1.0 to 1.5 arcsec from the star','weak event, 4 reference stars'),
'J130459':('C','W2 up 0.28 mag in 2021 with W1 flat, position not checked by image yet','too bright for the main sequence (about 7970 K, M_K 0.2)')}
M['J202237']=('C','series only; the nearest Gaia star (G 19.9) is too faint to be the 2MASS star, identification open','')
M['J085223']=('C','already up in 2014, visible light varies by 3 %; no image made','')
M['J212025']=('C','image: new light 0.3 arcsec from the star; significance 11 only','active red star (RS CVn type in SIMBAD), visible light varies by 0.1 mag')
def grade(c):
    for k,v in M.items():
        if k in c['id'] or ('KNOWN' in c['id'] and 0): return v
    if c['id'].startswith('KNOWN'): return ('known','positive control','')
    f=c['flags']; x=X.get(c['id'])
    if 'not asked' in f: return ('C','series only, Gaia step not done','')
    if 'hot star' in f or 'giant' in f: return ('out','hot star or giant: '+f,'disc of a Be star or giant variability')
    if x and x['off']>1.0: return ('out','position shift: light %.1f arcsec from the quiet centre'%x['off'],'')
    if 'YSO' in (c['gvar'] or '') or 'YSO' in c['simbad'] or 'TT' in c['simbad']: return ('young','young star by Gaia or SIMBAD','disc of a young star')
    if not f and c['sig']>=12: return ('B','passes the series and star parts; image not made','')
    return ('C','weak or blended: '+f,'')
w=csv.writer(open(D+'candidates.csv','w')); w.writerow('grade,name,route,gaia_dr4,ra,dec,G,teff_K,distance_pc,M_K,onset_year,class,significance,rise_W1_mag,rise_W2_mag,last_three_visits_W2_mag,T_extra_K,gaia_class,simbad,flags,what_was_checked,strongest_doubt'.split(',')); O=[]
for c in C:
    if c['id'] in('KNOWN_FlinkIR1',) or (c['id'].startswith('J180514') and c['route']=='sky pixel'): continue
    g=grade(c); n=lambda v,f='%.2f':'' if v is None or v!=v else f%v; O.append((g[0],c['id'],c['route'],c['gaia'],'%.5f'%c['ra'],'%.5f'%c['dec'],n(c['G']),n(c['teff'],'%.0f'),n(1000/c['plx'],'%.0f') if c['plx'] and c['plx']>0 else '',n(c['MK']),n(c['onset'],'%.1f'),c['kind']+str(c['cl']),n(c['sig'],'%.0f'),n(c['d1']),n(c['d2']),n(c['late']),n(c['T'],'%.0f'),c['gvar'],c['simbad'],c['flags'],g[1],g[2]))
r={'A':0,'B':1,'known':2,'young':3,'C':4,'out':5}; O.sort(key=lambda o:(r[o[0]],-float(o[12]))); w.writerows(O); from collections import Counter; print(len(O),Counter(o[0] for o in O)); [print(o[0],o[1],o[3],o[6:18]) for o in O if o[0] in 'AB' or o[0]=='young']
