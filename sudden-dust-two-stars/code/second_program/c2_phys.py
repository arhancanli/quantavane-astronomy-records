"""check2: per visit temperature and share of the extra light, colour of the extra visible light, chance of a hidden changing source, flags."""
import json,csv,sys,numpy as np
S='scratch/c2b/'; H='collisions/'; sys.path.insert(0,H+'check2/code'); import c2_verdict as V
K=json.load(open(S+'KEY_SEALED.json')); D=json.load(open(S+'blind_visits.json')); T0=dict(J195819=(6675,2017.6),J085453=(6049,2018.5),J184714=(5793,2021.4),J201112=(5139,2016.9),J063105=(6188,2016.9)); L=json.load(open(S+'gaia_lc.json')); h=1.4388e4
bb=lambda lam,T: 1/lam**3/(np.exp(h/lam/T)-1)
for r in K:
    if r['kind']!='claim': continue
    n=r['name']; v=V.visits(D[r['id']]); Ts,tc=T0[n]; q=[d for d in v if d['t']<tc]; q1=np.median([d[1]['f'] for d in q if 1 in d]); q2=np.median([d[2]['f'] for d in q]); s1=np.std([d[1]['f'] for d in q if 1 in d])/q1; s2=np.std([d[2]['f'] for d in q])/q2
    print('##',n,'quiet W1 %.2f mJy W2 %.2f mJy, scatter of the quiet visits %.1f%% %.1f%%, visits before %d, capital flags W1 %.2f W2 %.2f'%(q1,q2,100*s1,100*s2,len(q),np.mean([d[1]['flag'] for d in v if 1 in d]),np.mean([d[2]['flag'] for d in v])))
    for d in v:
        if d['t']<tc or 1 not in d: continue
        x1,x2=d[1]['f']-q1,d[2]['f']-q2; e1,e2=np.hypot(d[1]['ef'],q1*max(s1,.01)/2),np.hypot(d[2]['ef'],q2*max(s2,.01)/2); rng=np.random.default_rng(2); z=(x2+e2*rng.normal(size=1500))/np.maximum(x1+e1*rng.normal(size=1500),1e-6); t=[V.temp(a) for a in np.percentile(z,[84,50,16])]
        Tm=min(max(t[1],150),3000); f=x2/q2*(bb(4.603,Ts)/bb(4.603,Tm))*(Tm/Ts)**4
        g=[a for a in L.get(n,[]) if abs(a[0]-d['t'])<.12]; m0=np.median([a[1] for a in L[n] if a[0]<min(tc,2018.4)]) if n in L else 1; vis=' visible %+.1f%%'%(100*(np.mean([a[1] for a in g])/m0-1)) if g else ''
        print('   %.2f W1 %+.0f%% W2 %+.0f%% extra %.2f, %.2f mJy T %.0f (%.0f-%.0f) L_dust/L_star %.2f%%%s'%(d['t'],100*x1/q1,100*x2/q2,x1,x2,t[1],t[0],t[2],100*f,vis))
for n,tq,tp in (('J195819',2017.8,2018.5),('J085453',2018.4,2018.5)):
    a=np.array(L[n]); q=a[:,0]<tq; p=a[:,0]>tp; o=[]
    for k in (1,3,5):
        m=np.nanmedian(a[q,k]); z=a[p,k]/m-1; z=z[abs(z-np.nanmedian(z))<4*1.483*np.nanmedian(abs(z-np.nanmedian(z)))+1e-9]; o.append((np.nanmedian(z),1.25*np.nanstd(z)/np.sqrt(len(z)),1.25*np.nanstd(a[q,k]/m)/np.sqrt(q.sum()) if np.nanstd(a[q,k]/m)<.01 else 1.25*1.483*np.nanmedian(abs(a[q,k]/m-1))/np.sqrt(q.sum())))
    x=[(z[0],np.hypot(z[1],z[2])) for z in o]; R=x[1][0]/x[2][0]; eR=R*np.hypot(x[1][1]/x[1][0],x[2][1]/x[2][0]); Ts=T0[n][0]; Tt=np.arange(3000,30000,50); rr=[bb(.511,t)/bb(.777,t)/(bb(.511,Ts)/bb(.777,Ts)) for t in Tt]; wm=lambda l:(h/l/Ts)/(1-np.exp(-h/l/Ts)); print(n,'extra visible light % G,BP,RP',[(round(100*z[0],2),round(100*z[1],2)) for z in x],'BP/RP ratio of extra against star %.2f +- %.2f -> colour temperature %.0f (%.0f-%.0f) K; whole star hotter would give %.2f'%(R,eR,np.interp(R,rr,Tt),np.interp(R-eR,rr,Tt),np.interp(R+eR,rr,Tt),wm(.511)/wm(.777)))
need=dict(J195819=3.3,J085453=1.1,J184714=2.0,J201112=2.5,J063105=1.0); W=[]
for t in ('lpv','yso','cv','agn','unclear','cep'):
    for r in csv.DictReader(open(H+f'data/vw_{t}.csv')):
        try: m,a=float(r['w2mag']),float(r['w2_amp']); W.append((float(r['ra']),float(r['dec']),171.787e3*10**(-.4*m)*(10**(.4*a)-1)))
        except ValueError: pass
W=np.array(W)
for r in K:
    if r['kind']=='claim': ra,de=float(r['ra']),float(r['dec']); d=np.hypot((W[:,0]-ra)*np.cos(np.radians(de)),W[:,1]-de)<1.5; k=(d&(W[:,2]>need[r['name']])).sum(); rho=max(k,1)/(np.pi*(1.5*3600)**2); print('chance',r['name'],'VarWISE sources of these classes in 1.5 deg',d.sum(),'with a W2 swing above',need[r['name']],'mJy:',k,'-> per square arcsec %.1e, inside 0.5 arcsec %.1e, times 61,402 stars searched %.4f'%(rho,rho*np.pi*.25,rho*np.pi*.25*61402))
