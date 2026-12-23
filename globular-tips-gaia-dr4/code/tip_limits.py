"""Limits on g13 = g_ae/1e-13 from the 24 cluster tips, with the DR4 distance scale.  python code/tip_limits.py [toys N]
-> logs/tip_limits.log, data/limits_by_choice.csv, data/limits_by_offset.csv, data/limits_by_error.csv, (toys) logs/tip_toys_N.log
Likelihood: difference d between the brightest star and the tip for a small number of giants, p(d) ~ f F^k G^N' / (F+G)^(N'+k+2), F = stars between tip and star, G = stars in the 2.5 mag below it, luminosity function 10^(0.25 m); the d axis of each cluster is stretched so that its median is the published correction. Common errors by random draws. Limits at 95 per cent with the physical boundary g >= 0: drop of 2.71 in 2 ln L from the best allowed value; Bayesian with a flat prior in g and in g^2."""
from tips_lib import *
import sys
from scipy.interpolate import CubicSpline
R=[{k:float(v) for k,v in r.items()} for r in rows('tips.csv')]; R=[r for r in R if not r['hot']]; n=len(R)
gg=np.r_[np.arange(0,2.01,.05),np.arange(2.1,4.01,.1)]; u=np.arange(-3,4.001,.005); ND=6000
def kern(med,N,k,sg):
    d=np.arange(0,2.5,.002)+.001; b=.25; F=10**(b*d)-1; G=10**(b*(d+2.5))-10**(b*d); f=10**(b*d); M=N-1
    l=np.log(f)+k*np.log(F)+M*np.log(G)-(M+k+2)*np.log(F+G); p=np.exp(l-l.max()); c=np.cumsum(p)/p.sum(); d=d*med/np.interp(.5,c,d)
    q=np.interp(np.linspace(.0005,.9995,1000),c,d); K=np.zeros_like(u)
    for x in q: K+=np.exp(-.5*((u-x)/sg)**2)
    return np.log(K/(sg*1000)+1e-30),q
def setup(non=False):
    S=[]
    for r in R:
        s,mt,N,k,dm=(r['ms_non'],r['mt_non'],r['n_non'],r['k_non'],r['dmeth']) if non else (r['ms'],r['mt'],r['n'],r['k'],r['dvar']); sg=np.sqrt(r['gstat']**2+dm**2+(.184*r['emh'])**2); K,q=kern(s-mt,N,k,sg); S.append((s,K,q,sg,s-mt))
    return [np.array([a[i] for a in S]) for i in range(5)]
th=np.array([r['mth'] for r in R]); mh=np.array([r['mh'] for r in R]); RS={k:np.array([resp(m,k,gg) for m in mh]) for k in('S20','G26')}
M5=('sRV','sEBV','sFe','sage','sY'); M6=M5+('sdist',)
def like(X,K,shift,ecom,modes,offs=True,kinds=('S20','G26')):
    A=np.array([[r[m] for m in modes] for r in R]); e=np.random.default_rng(3).normal(size=(ND,len(modes)))@A.T; c=np.random.default_rng(4).normal(0,ecom,ND); base=(X-shift-th)[None,:]+e+c[:,None]; j=np.arange(n)[None,:]
    def L(off):
        z=(base-off-u[0])/.005; i=np.clip(z.astype(int),0,len(u)-2); t=np.clip(z-i,0,1); l=(K[j,i]*(1-t)+K[j,i+1]*t).sum(1); m=l.max(); return m+np.log(np.exp(l-m).mean())
    D=np.arange(-.45,.55,.01); return D,(np.array([L(o) for o in D]) if offs else None),{k:np.array([L(-RS[k][:,i]) for i in range(len(gg))]) for k in kinds}
def offset(D,LD):
    f=np.arange(-.45,.54,.001); q=CubicSpline(D,-2*LD)(f); q-=q.min(); ok=f[q<1]; return float(f[q.argmin()]),float((ok[-1]-ok[0])/2),float(np.interp(0,f,q))
def limits(LG):
    h=np.arange(0,4,.002); w=np.interp(h,gg,-2*(LG-LG.max())); w-=w.min(); i=w.argmin(); a=h[(h>h[i])&(w>2.706)]; p=np.exp(-w/2); c=np.cumsum(p); d=np.cumsum(p*h); return float(h[i]),float(a[0]) if len(a) else 9.99,float(np.interp(.95,c/c[-1],h)),float(np.interp(.95,d/d[-1],h))
Xv,Kv,Qv,Sg,Md=setup(); Xn,Kn,*_=setup(True); BC=math.hypot(.038,.04)
def case(s,es,eth,X=None,K=None,modes=M5):
    X=Xv if X is None else X; K=Kv if K is None else K; D,LD,LG=like(X,K,s,math.hypot(es,eth),modes); o=offset(D,LD); _,_,E=like(th+s+Md if K is Kv else X*0+th+s+np.array([r['ms_non']-r['mt_non'] for r in R]),K,s,math.hypot(es,eth),modes,False); return o,limits(LG['S20']),limits(LG['G26']),limits(E['S20'])[1],limits(E['G26'])[1]
if __name__=='__main__' and len(sys.argv)==1:
    out=open(LOGS+'tip_limits.log','w')
    def say(*a): s=' '.join(map(str,a)); print(s,flush=True); out.write(s+'\n'); out.flush()
    say('tips observed minus predicted (+ = fainter; 2 ln L drop at 0) | limits g13: drop 2.71, flat in g, flat in g^2; best g; expected without axions | Straniero response | Gontcharov response'); T=[]
    def go(name,s,es,eth,theo,**k):
        o,a,b,ea,eb=case(s,es,eth,**k); T.append((name,round(s,3),round(es,3),theo,*[round(x,3) for x in o],*[round(x,2) for x in a[1:]],round(ea,2),*[round(x,2) for x in b[1:]],round(eb,2),round(a[0],2),round(b[0],2)))
        say(f'{name:44s} s {s:+.3f}+-{es:.3f} theory {theo:22s} tips {o[0]:+.3f}+-{o[1]:.3f} ({o[2]:.1f}) | {a[1]:.2f} {a[2]:.2f} {a[3]:.2f} best {a[0]:.2f} exp {ea:.2f} | {b[1]:.2f} {b[2]:.2f} {b[3]:.2f} best {b[0]:.2f} exp {eb:.2f}')
    go('published distances',0.,0.,.023,'0.023',modes=M6)
    s24,e24,_=shift(G24,2.5,2); s27,e27,_=shift(G27,2.5,2); r24,q24,_=shift(G24); r27,q27,_=shift(G27); TH=((.023,'0.023'),(.038,'0.038'),(BC,'0.038 + 0.04 bolometric'),(.10,'0.10 together'))
    go('27 clusters, offset 0 +- 3 (rule)',r27,q27,.023,'0.023'); go('24 clusters, offset 0 +- 3 (rule)',r24,q24,.023,'0.023')
    for nm,s,e in(('24 clusters',s24,e24),('27 clusters',s27,e27)):
        for a,b in TH: go(nm,s,e,a,b)
    b,eb,_=shift(ALL,2.5,2,key=BV); go('24 clusters, scale through BV21',.0125+b,math.hypot(eb,.011),BC,TH[2][1]); go('24 clusters, stars that do not vary',s24,e24,BC,TH[2][1],X=Xn,K=Kn)
    with open(DATA+'limits_by_choice.csv','w',newline='') as f: w=csv.writer(f); w.writerow('clusters_and_scale,s_mag,e_s_mag,theory_error,tip_offset,e_tip_offset,drop_at_zero,S_limit,S_flat_g,S_flat_g2,S_expected,G_limit,G_flat_g,G_flat_g2,G_expected,S_best,G_best'.split(',')); w.writerows(T)
    O=[]
    for z in(-1,0,1,2,2.5,3,4,5,6):
        for nm,ns in(('24',G24),('27',G27)): s,e,_=shift(ns,z,2); D,LD,LG=like(Xv,Kv,s,math.hypot(e,BC),M5); o=offset(D,LD); O.append((nm,z,2,round(s,3),round(e,3),round(o[0],3),round(limits(LG['S20'])[1],2),round(limits(LG['G26'])[1],2),round(limits(LG['S20'])[3],2),round(limits(LG['G26'])[3],2))); say('offset',*O[-1])
    with open(DATA+'limits_by_offset.csv','w',newline='') as f: w=csv.writer(f); w.writerow('clusters,offset_uas,e_offset_uas,s_mag,e_s_mag,tip_offset,S_limit,G_limit,S_flat_g2,G_flat_g2'.split(',')); w.writerows(O)
    Q=[]
    for c in(.02,.03,.04,.05,.06,.07,.08,.10,.12,.14): _,_,LG=like(Xv,Kv,s24,c,M5,False); _,_,E=like(th+s24+Md,Kv,s24,c,M5,False); Q.append((c,*[round(limits(x[k])[1],3) for x in(LG,E) for k in('S20','G26')])); say('common error',*Q[-1])
    with open(DATA+'limits_by_error.csv','w',newline='') as f: w=csv.writer(f); w.writerow('common_error_mag,S_limit,G_limit,S_expected,G_expected'.split(',')); w.writerows(Q)
    say('RESULT rows',len(T),len(O),len(Q))
elif __name__=='__main__':
    N=int(sys.argv[2]); s,e,_=shift(G24,2.5,2); ec=math.hypot(e,BC); g=np.random.default_rng(20261224); A=np.array([[r[m] for m in M5] for r in R]); V=[]; out=open(LOGS+f'tip_toys_{N}.log','w'); ND=2000
    for i in range(N):
        d=np.array([q[g.integers(1000)] for q in Qv]); x=th+s+d+Sg*g.normal(size=n)+A@g.normal(size=len(M5))+g.normal(0,ec); _,_,LG=like(x,Kv,s,ec,M5,False); V.append([limits(LG[k])[1] for k in('S20','G26')])
        if i%50==49: q=np.quantile(np.array(V),(.16,.5,.84),axis=0).round(2); t=f'toys {i+1}: expected limit 16/50/84 per cent, Straniero {q[0,0]} {q[1,0]} {q[2,0]}, Gontcharov {q[0,1]} {q[1,1]} {q[2,1]}'; print(t,flush=True); out.write(t+'\n'); out.flush()
    out.write('RESULT %d\n'%len(V)); print('RESULT',len(V))
