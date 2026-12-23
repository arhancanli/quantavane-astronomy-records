import sys,os,numpy as np,pandas as pd; sys.path.insert(0,'./first_program'); import wdfit as W; from one import ls
def fov(sid,sub='ea/'):
    z=np.load(W.D+sub+'%s.npz'%sid,allow_pickle=True); o=[]
    for k,tid in enumerate(z['transit_id'].astype(np.int64)):
        w,e,u,psi=[np.asarray(z[x][k],float) for x in('centroid_pos_al','centroid_pos_error_al','used_by_agis_al','scan_pos_angle')]; ok=(u>0)&np.isfinite(w)&np.isfinite(e)&(e>0)&np.isfinite(psi)
        if ok.sum()<2 or not np.isfinite(z['obs_time_bary_corr'][k]): continue
        o.append(((int(tid)>>17)*204800*1.00000001+0.1206873e18+float(z['obs_time_bary_corr'][k]),(int(tid)>>15)&3))
    return np.array([x[1] for x in sorted(o)])
if __name__=='__main__':
    d=pd.read_csv(W.D+'excess.csv'); R=[]
    for lab,q in (('blue 1.75+, G 11-14',(d.nu>1.75)&d.G.between(11,14)&(d.r5<12)),('1.55-1.68, G 11-14.5',d.nu.between(1.55,1.68)&d.G.between(11,14.5)&(d.r5<3))):
        T=[];F=[];Y=[];E=[];I=[]
        for i in d[q].id:
            S=W.load(i); f=fov(i); assert len(f)==len(S['t']); sig=S['e']*1.06; r=ls(S,5,sig)[3]*sig; T+=list(S['t']);F+=list(f);Y+=list(r);E+=list(sig);I+=[i]*len(f)
        T,F,Y,E=map(np.array,(T,F,Y,E)); print(lab,q.sum(),'stars; scatter %.3f mas; fov values'%(1.4826*np.median(abs(Y))),np.unique(F,return_counts=True)); 
        for f in np.unique(F):
            m=[]; 
            for a in np.arange(-3,2.75,.5): k=(F==f)&(T>=a)&(T<a+.5)&(abs(Y)<.6); m.append('%.3f(%.3f)'%(np.median(Y[k]),1.25*Y[k].std()/np.sqrt(max(k.sum(),1))) if k.sum()>5 else '-')
            print('  telescope',f,' '.join(m))
def cfac(sid,sub='ea/'):
    """colour factor per transit, same weights and order as wdfit.load"""
    p=W.D+'cf/%s.npz'%sid
    if not os.path.exists(p): return None
    z=np.load(W.D+sub+'%s.npz'%sid,allow_pickle=True); q=np.load(p,allow_pickle=True)['cf']; o=[]
    if len(q)!=len(z['transit_id']): return None
    for k,tid in enumerate(z['transit_id'].astype(np.int64)):
        w,e,u,psi=[np.asarray(z[x][k],float) for x in('centroid_pos_al','centroid_pos_error_al','used_by_agis_al','scan_pos_angle')]; ok=(u>0)&np.isfinite(w)&np.isfinite(e)&(e>0)&np.isfinite(psi)
        if ok.sum()<2 or not np.isfinite(z['obs_time_bary_corr'][k]): continue
        c=np.asarray(q[k],float); o.append(((int(tid)>>17)*204800*1.00000001+0.1206873e18+float(z['obs_time_bary_corr'][k]),np.average(np.where(np.isfinite(c),c,0)[ok],weights=1/e[ok]**2)))
    return np.array([x[1] for x in sorted(o)])
