"""all strict passes of all routes in one list with the star part of the rule -> data/cands.json, candidates.csv"""
import json,csv,os,glob,numpy as np; D='collisions/'; J=lambda f:json.load(open(D+'data/'+f)) if os.path.exists(D+'data/'+f) else []
V=J('vet.json') or {}; vw={r['id']:r for r in csv.DictReader(open(D+'data/vwsel.csv'))}; O=[]; seen=set(); F=lambda x:float(x) if x not in('',None) else float('nan')
for f,route in (('jV.json','VarWISE'),('jVB.json','VarWISE'),('jA.json','dip'),('jP.json','sky pixel')):
    for q in J(f):
        if q['why'] or q['id'] in seen: continue
        seen.add(q['id']); r=q['row']; w=vw.get(q['id'],{}); v=V.get(q['id'],{}); g=(v.get('g') or [None])[0] if v.get('ok') else None
        if g and g['sep']>1.5: g=None
        c=dict(id=q['id'],route=route,ra=float(r['ra']),dec=float(r['dec']),vet=bool(v.get('ok')),gaia=g['source_id'] if g else '',G=F(g['phot_g_mean_mag']) if g else F(r['G']),bprp=F(g['bp_rp']) if g else None,plx=F(g['parallax']) if g else None,plxe=F(g['parallax_error']) if g else None,ruwe=F(g['ruwe']) if g else None,gvar=(g or {}).get('phot_variable_best_class',''),onset=2000+(q['ser'][max(q['on']-1,0)][0]-51544.5)/365.25,before=2000+(q['ser'][max(q['on']-2,0)][0]-51544.5)/365.25,cl=q['cl'],kind=q['kind'],sig=q['sig'],d1=q['d1'],d2=q['d2'],T=q['T'],r=q['r'],er=q['er'],late=q['late'],W2=q['b2'],simbad=w.get('simbad') or r.get('simbad') or '',U=q['U'])
        jk=F(w.get('JK') or r.get('JK')); K=F(r.get('K')) if r.get('K') else (F(w['w1'])+.05 if w else c['W2']+.05); p=c['plx'] or np.nan; c['MK']=K+5*np.log10(p/100) if p>0 else float('nan'); c['MG']=c['G']+5*np.log10(p/100) if p>0 else float('nan'); c['JK']=jk
        ap=(v.get('ap') or [{}])[0]; c['teff']=F(ap.get('teff_gspphot')); c['AG']=F(ap.get('ag_gspphot')); c['dist']=F(ap.get('distance_gspphot')); w=[]
        if not g: w.append('no Gaia star' if c['vet'] else 'Gaia not asked yet')
        else:
            sn=p/c['plxe']; 
            if not sn>5: w.append('parallax')
            elif c['MK']<1.0: w.append('giant?')
            if c['teff']>9500 or (jk<.1 and c['MK']<1.5): w.append('hot star')
            nb=[x for x in v['g'] if x is not g and x['source_id']!=c['gaia'] and F(x['phot_g_mean_mag'])<c['G']+2.5]; c['nb']=' '.join('%.1f:%.1f'%(x['sep'],F(x['phot_g_mean_mag'])) for x in nb)
            if nb: w.append('blend')
            red=[x for x in v['g'] if x['source_id']!=c['gaia'] and F(x['bp_rp'])>c['bprp']+.8 and F(x['phot_g_mean_mag'])-c['G']<4]
            if red and not nb: w.append('red neighbour')
        c['flags']=','.join(w); O.append(c)
O.sort(key=lambda c:(len(c['flags'])>0,-c['sig'])); json.dump(O,open(D+'data/cands.json','w')); print(len(O),'passes;','clean',sum(not c['flags'] for c in O))
for c in O: print('%-22s %-9s G%.1f BR%.2f T%5.0f d%4.0fpc MK%.1f on %.1f %s%d sig%.0f dW2 %.2f late %.2f T~%.0f %s %s [%s]'%(c['id'][:22],c['route'],c['G'],c['bprp'] or 0,c['teff'],1000/(c['plx'] or np.nan),c['MK'],c['onset'],c['kind'],c['cl'],c['sig'],c['d2'],c['late'],c['T'],c['gvar'][:9],c['simbad'][:12],c['flags']))
