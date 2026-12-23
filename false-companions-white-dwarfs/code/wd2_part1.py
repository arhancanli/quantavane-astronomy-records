import sys; sys.path.insert(0,'.')
from wd2_raw import *; import pandas as pd,os
A=pd.read_csv('data/scan_all.csv'); out=[]
def sol(sid):
    for n in ('acc','acc_supp','orb','orb_supp','mul','mul_supp'):
        d=pd.read_csv('data/dr4_%s.csv'%n,low_memory=False); d=d[d.source_id==sid]
        if len(d): return n,d.iloc[0]
def along(n,r,d):
    t,p,*_=d; c=np.zeros(len(t))
    if 'period' in r and np.isfinite(r.get('period',np.nan)): X=kep(t,r.period/365.25,r.eccentricity,r.t_periastron/365.25,np.radians(r.arg_periastron),np.radians(r.pos_ascending_node),np.radians(r.inclination),r.semi_major_axis); c+=X[0]*np.sin(p)+X[1]*np.cos(p)
    if 'acceleration_ra' in r and np.isfinite(r.acceleration_ra): j=[r.get('derivative_acceleration_ra',0),r.get('derivative_acceleration_dec',0)]; j=[0 if not np.isfinite(q) else q for q in j]; c+=(r.acceleration_ra*t*t/2+j[0]*t**3/6)*np.sin(p)+(r.acceleration_dec*t*t/2+j[1]*t**3/6)*np.cos(p)
    return c
for sid,name in ((470826482637310848,'Stein 2051 B'),(3320184202856435840,'G 99-47'),(1711005951573009792,'EGGR 199'),(2552928187080872832,'van Maanen 2'),(5717278911884258176,'LP 783-3')):
    if not os.path.exists('../data/ea/%d.npz'%sid): print(name,'no raw positions'); continue
    d=load(sid); n,r=sol(sid); C=along(n,r,d); vu=r['rv_used_in_astrometry'] if 'rv_used_in_astrometry' in r and np.isfinite(r['rv_used_in_astrometry']) else r.rv1; o=dict(source_id=sid,name=name,table=n,transits=tr(d),ccd=len(d[0]),v_used=vu)
    x,c,l,s=fitlin(d,0.,C,free=True); o['v_pub']=x[5]; o['ev_pub']=c[5,5]**.5; S=s                     # published solution taken out, velocity free
    x,c,l,s0=fitlin(d,0.,None,free=True); o['v_free']=x[5]; o['ev_free']=c[5,5]**.5; o['plx']=x[2]; o['eplx']=c[2,2]**.5       # no companion, velocity free
    def chi(v,cc,quad=False):
        x,cv,_,_=fitlin(d,v,cc,quad); t,p,f,w,e,_i=d; rho=RHO(v,x[2]); q=1/(1+rho*t); m=x[0]*np.sin(p)+x[1]*np.cos(p)+x[2]*q*f+t*q*(x[3]*np.sin(p)+x[4]*np.cos(p))
        if quad: m=m+t*t/2*(x[5]*np.sin(p)+x[6]*np.cos(p))
        r_=(w-(0 if cc is None else cc)-m)/e; return float((9*S*S*np.log1p((r_/(3*S))**2)).sum()/S/S),x,cv
    o['c_pub_vused']=chi(vu,C)[0]; o['c_pub_v0']=chi(0,C)[0]; o['c_none_v0']=chi(0,None)[0]; o['c_none_vused']=chi(vu,None)[0]; q,x,cv=chi(0,None,True); o['c_acc_v0']=q; mu=x[3:5]/np.hypot(*x[3:5]); o['acc_par'],o['acc_perp'],o['acc_err']=x[5]*mu[0]+x[6]*mu[1],-x[5]*mu[1]+x[6]*mu[0],(cv[5,5]*mu[0]**2+cv[6,6]*mu[1]**2)**.5; o['c_free']=chi(o['v_free'],None)[0]
    st=[np.array([np.log(P/365.25),np.log(e/(.98-e)),tp/365.25*1.]) for P in (700,1300,1900,2600) for e,tp in ((.2,0.),(.2,P/2),(.6,0.),(.6,P/2))]
    if 'period' in r and np.isfinite(r.get('period',np.nan)) and r.period>100:
        for k,v in (('u',vu),('0',0.),('f',o['v_free'])): b=orbfit(d,v,st,S); o.update({k+'_'+q:w for q,w in b.items()}); o['c_orb_'+k]=b['loss']/S/S
        o.update(pubP=r.period,pube=r.eccentricity,puba0=r.semi_major_axis,pubi=r.inclination,pubOm=r.pos_ascending_node%180)
    out.append(o); print('\n'+name,n,' '.join('%s=%s'%(k,round(v,3) if isinstance(v,float) else v) for k,v in o.items()),flush=True)
pd.DataFrame(out).to_csv('data/part1_raw.csv',index=False); print('RESULT done')
