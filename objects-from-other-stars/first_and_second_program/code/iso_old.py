"""Old surveys: exposure (finds per unit density, in au^3) for each magnitude, epoch, class; calibrated on near-Earth asteroids."""
import sys,json; sys.path.insert(0,'code'); import iso_core as c, numpy as np
cal=dict(PS1a=.59,PS1=.59,PS2=.59,G96a=2.26,G96=2.26,V703=2.26,ATN=.70,ATS=.70,ZTF=.20); raw=len(sys.argv)>1 and sys.argv[1]=='raw'
if not raw:
    for s in c.S: c.S[s]['p']*=cal[s]
out={}
for kin in ('G','young','M'):
    for act,Hs in ((False,[18,19,20,21,22.1,23,24,25] if kin=='G' else [22.1]),(True,[7,8,9,10,11,12,13] if kin=='G' else [10])):
        for H in Hs:
            r,_=c.old_rates(float(H),act,40000 if not act else 15000,int(H*10)+7,kin); ex={ep:r[ep]*c.EPOCH[ep][0] for ep in c.EPOCH}; pre=ex['2010.5-2014.0']+ex['2014.0-2017.8']; post=sum(ex.values())-pre
            out['%s_%s_%.1f'%(kin,'act' if act else 'inert',H)]=dict(rates={k:float(v) for k,v in r.items()},pre=float(pre),post=float(post)); print(kin,'active' if act else 'inert','H %.1f'%H,'exposure before 1I %.3g, after %.3g au^3;'%(pre,post),'a year now %.3g; PS1 %.3g PS2 %.3g G96 %.3g ATLAS-N %.3g ZTF %.3g'%tuple(r[k] for k in ('2022.0-2026.98','PS1','PS2','G96','ATN','ZTF')),flush=True)
json.dump(out,open('results/old_%s.json'%('raw' if raw else 'cal'),'w'))
