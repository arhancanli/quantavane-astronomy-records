"""Errors from the comparison stars, zero point per visit, rule tests, result table."""
import numpy as np,pandas as pd,pickle,warnings; warnings.filterwarnings("ignore")
S='scratch/coll2/'; H='./'
mad=lambda x,a=None:1.4826*np.nanmedian(np.abs(x-np.nanmedian(x,axis=a,keepdims=a is not None)),axis=a)
def load(b,name='main'):
    o=pickle.load(open(S+'fit_w%d.pkl'%b,'rb')); L=o[name]; F=np.array([q['F'] for q in L]); e=np.array([q['e'] for q in L]); nf=np.array([q['nf'] for q in L]); F[nf<3]=np.nan; F=F/o['scale']; e=e/o['scale']; yr=2000+(o['mjd']-51544.5)/365.25
    med=np.nanmedian(F,1); c=np.arange(12,len(F)); 
    good=c[(med[c]>0)&(np.nanmedian(e[c]/med[c,None],1)<0.15)]                      # comparison stars that are measured at all
    zp=np.ones(F.shape[1])
    for _ in range(3): r=F[good]/zp/np.nanmedian(F[good]/zp,1,keepdims=True); zp*=np.nanmedian(r,0)
    F=F/zp; e=e/zp; med=np.nanmedian(F,1); r=(F-med[:,None])/med[:,None]
    # error model: err^2 = (kF)^2 + (q)^2 + formal^2, k and q from the comparison stars (robust scatter against flux), visit by visit factor
    sc=mad(r[good],1)*np.sqrt(F.shape[1]/(F.shape[1]-1)); fm=np.nanmedian(e[good]/med[good,None],1); m=med[good]
    best=(1e9,)
    for k in np.linspace(0,0.08,41):
        for q in np.linspace(0,0.3,61):
            p=np.sqrt(k**2+(q/m)**2+fm**2); v=np.nanmedian(np.abs(np.log(sc/p)))
            if v<best[0]: best=(v,k,q)
    _,k,q=best; E=np.sqrt((k*med[:,None])**2+q**2+e**2); per=mad((r*med[:,None]/E)[good],0); E=E*np.maximum(per,0.8)
    return dict(F=F,E=E,med=med,yr=yr,zp=zp,k=k,q=q,good=good,sc=sc,per=per,nf=nf,L=L)
def stats(d,i):
    F,E=d['F'][i],d['E'][i]; ok=np.isfinite(F); a=ok&(d['yr']<2012); l=np.where(ok)[0][-4:]; w=lambda s:(np.sum(F[s]/E[s]**2)/np.sum(1/E[s]**2),np.sum(1/E[s]**2)**-.5)
    m0,e0=w(np.where(a)[0]) if a.any() else (np.nan,np.nan); m1,e1=w(l); z=(F-np.nanmedian(F))/E; s1=(m1-m0)/np.hypot(e0,e1); up,dn=(z>5).sum(),(z<-5).sum()
    return dict(f2010=m0,e2010=e0,f2023=m1,e2023=e1,step=s1,amp=(np.nanmax(F)-np.nanmin(F))/np.nanmedian(F),dstep=(m1-m0)/np.nanmedian(F),zmax=np.nanmax(np.abs(z)),nup=up,ndn=dn,chi=np.nansum(z**2)/(ok.sum()-1))
if __name__=='__main__':
    lab=['S%02d'%i for i in range(1,13)]; T=[]
    for name in ('main','bright','free'):
        for b in (1,2):
            d=load(b,name); st=pd.DataFrame([stats(d,i) for i in range(len(d['F']))]); g=d['good']
            print('\n== %s W%d'%(name,b),'comparison stars %d'%len(g),'floor %.3f + %.3f mJy'%(d['k'],d['q']),'median scatter %.3f'%np.median(d['sc']),'zp',np.round(d['zp'],3).min(),np.round(d['zp'],3).max(),'per-visit',np.round(d['per'],2).max())
            cz=np.maximum(st.zmax.values,np.abs(st.step.values))[g]; print('comparison: max|z| 50/90/95/99 %%: %s'%np.round(np.nanpercentile(cz,[50,90,95,99]),1),' n with >5 sigma: %d'%((np.abs(st.step[g])>5)|(np.maximum(st.nup[g],st.ndn[g])>=2)).sum())
            t=st.iloc[:12].copy(); t.insert(0,'star',lab); t['pct']=[(cz<max(a,abs(c))).mean() for a,c in zip(t.zmax,t.step)]; print(t.round(3).to_string(index=False)); T.append(t.assign(fit=name,band=b))
            if name=='main': np.savez(S+'ser_w%d.npz'%b,F=d['F'],E=d['E'],yr=d['yr'],med=d['med'],good=g,zp=d['zp'],nf=d['nf'])
    pd.concat(T).to_csv(S+'stats.csv',index=False)
