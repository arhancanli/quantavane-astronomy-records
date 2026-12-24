"""Old surveys, calibrated, small pieces."""
import sys,json; sys.path.insert(0,'code'); import iso_core as c, numpy as np
cal=dict(PS1a=.59,PS1=.59,PS2=.59,G96a=2.26,G96=2.26,V703=2.26,ATN=.70,ATS=.70,ZTF=.20)
for s in c.S: c.S[s]['p']*=cal[s]
JOB={'a':[('G',0,h,8000) for h in (6,8,10,12,14,16)],'b':[('G',0,h,25000) for h in (17,18,19,20,21,22.1,23,24,25)],'c':[('G',1,h,5000) for h in (8,9,10,11,12,13)],'d':[('young',0,22.1,40000),('M',0,22.1,40000),('young',1,9,5000),('M',1,9,5000)]}[sys.argv[1]]
for kin,act,H,n in JOB:
    r,_=c.old_rates(float(H),bool(act),n,int(H*10)+7,kin); ex={ep:r[ep]*c.EPOCH[ep][0] for ep in c.EPOCH}; pre=ex['2010.5-2014.0']+ex['2014.0-2017.8']; post=sum(ex.values())-pre
    json.dump(dict(kin=kin,act=act,H=H,rates={k:float(v) for k,v in r.items()},pre=float(pre),post=float(post)),open('results/oldcal_%s_%s_%.1f.json'%(kin,'act' if act else 'inert',H),'w'))
    print(kin,'active' if act else 'inert','H %.1f'%H,'before 1I %.3g, after %.3g au^3, a year now %.3g, ATLAS alone %.3g'%(pre,post,r['2022.0-2026.98'],r['ATN']),flush=True)
