# what the published kinds of number give for mergers without growth, at the loudness of GW250114 (LVK: X = difference of means / root of the summed variances, one tone from 10.5 Mf, before: up to 40 M before the peak)
# and of GW150914 (Isi et al.: share of the posterior, one tone 3 ms after the peak, before: up to the peak, one amplitude for both detectors) -> published.json
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from tied import *; from endings import *
N=800; rng=np.random.default_rng(6); P=spinpool(rng); out={}; print('START',time.ctime(),flush=True)
def stat(L,LA,b): w=np.exp(L-L.max()).sum(-1); w/=w.sum(); Af=np.exp(LA); mu=(w*Af).sum(); v=(w*Af*Af).sum()-mu*mu; Ai=np.exp(b); c=np.cumsum(w)-w/2; return (mu-Ai.mean())/np.sqrt(v+Ai.var()),1-np.interp(b,LA,c).mean()
n='GW250114_082203'; amin,alvk=areas(np.load(f'{FIRST}/on_{n}.npz')['P40'],P,rng); p=getpre(n); d=[Det(n,i) for i in ('H1','L1')]; out['GW250114 measured']={}
for w in (.1,.4): r=Ring(d,p['tp']+10.5*p['Mf']*MS,round((lnAf(p)-.4)/DY)*DY,w); L=r.like(kind='amp1')+jac(r); X,g=stat(L,r.LA,alvk); out['GW250114 measured'][f'{w}']=dict(X=X,share_sigma=float(sig(1-g)),ring=float(np.sqrt(loud(r)[0].sum()))); print(n,w,out['GW250114 measured'][f'{w}'],flush=True)
for n,x,key in (('GW250114_082203',10.5,'P40'),('GW150914',None,'P0')):
    p=getpre(n); d=[Det(n,i) for i in ('H1','L1')]; M=p['M']; t0=p['tp']+x*p['Mf']*MS if x else np.array([.0260,.0260+p['tp'][1]-p['tp'][0]]); r=Ring(d,t0,round((lnAf(p)-.4)/DY)*DY); z=tie(p,d); a=areas(np.load(f'{FIRST}/on_{n}.npz')[key],P,rng)[1]; a=a-np.median(a); R2,_=loud(r); rho=np.sqrt(R2.sum()-4); bank=noisebank(d,r,N,rng); at=np.log(M**2*(1+Q*Q)/(1+Q)**2); f0,u0,_=ftau(np.log((EF*M)**2*(1+s1(AF))/2),AF); gz=[1.,z]; o=out[n]=dict(ring=float(rho),signals=N,endings={})
    def shape(i,lnA,sp,f): t,_=d[i].cut(t0[i],t0[i]+r.dur); s=np.maximum(t-p['tp'][i],0); u=(t-p['tp'][i])/(M*MS); f1,u1,_=(f0,u0,0) if lnA is None else ftau(lnA,sp); return d[i].Li(len(t))@(np.exp(np.interp(u,XG,lA_,right=-30)-s*(1/u1-1/u0))*np.cos(np.interp(u,XG,ph_)*SG+2*np.pi*(f1-f0)*s+f))
    for lab in ('G','N0t','N0m','N3m','N7m'):
        y,sp,am,_=END[lab]; lnA=None if y=='rel' else at; phi=rng.uniform(0,2*np.pi,N); g=[abs(gz[q])*(np.cos(phi+np.angle(gz[q]))[:,None]*shape(q,lnA,sp,0.)+np.sin(phi+np.angle(gz[q]))[:,None]*shape(q,lnA,sp,np.pi/2)) for q in (0,1)]
        k=rho/np.sqrt((g[0]**2).sum(1)+(g[1]**2).sum(1)).mean() if am=='match' else rho/np.sqrt(sum(abs(gz[q])**2*((shape(q,None,0,0.)**2).sum()+(shape(q,None,0,np.pi/2)**2).sum())/2 for q in (0,1))); sh=rng.choice(a,N); O=[]
        for j in range(N): yy=[bank[q][j]+g[q][j]*k for q in (0,1)]; O.append(stat(r.like(yy,'amp1')+jac(r) if x else tiedlike(r,z,yy),r.LA,at+a[::3]-sh[j]))
        O=np.array(O); o['endings'][lab]=dict(X=[O[:,0].mean(),O[:,0].std()],X_reaches_44=int((O[:,0]>=4.4).sum()),X_reaches_3=int((O[:,0]>=3).sum()),share_median=float(np.median(O[:,1])),reaches_95=np.mean(O[:,1]>=.95),reaches_97=np.mean(O[:,1]>=.97)); print(n,lab,o['endings'][lab],flush=True)
json.dump(out,open(D+'/published.json','w'),indent=1,default=float); print('RESULT',len(out),time.ctime())
