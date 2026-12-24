# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# extra (named in RULE.md as the claim's own caveat): is it a zone, or only a steep fall of the lighter mass? rival fitted to the OLD events, then scored on the new; how many heavy events decide
import sys,os; from gapcore import *
P=np.array([(m0,s,b) for m0 in np.arange(25,85,5.) for s in (4,6,8,12,20,40) for b in (.5,1.5,2.5,3.5)]); lf=lambda m2:P[:,2][:,None]*log(m2)[None]-np.log1p((m2[None]/P[:,0][:,None])**P[:,1][:,None])
BF=np.zeros((len(P),len(M1)))
for k,(m0,s,b) in enumerate(P):
    y=M2**(b+1)/(1+(M2/m0)**s)*VTG*dl; C=np.concatenate([np.zeros((len(M1),1)),np.cumsum((y[:,1:]+y[:,:-1])/2,1)],1); BF[k]=upto(C,M1)
def zf(m1,m2,w):
    k=(m1>15)&(m2>3)&(m1<299)&(m2<=m1); n0=len(m1); m1,m2,w=m1[k],m2[k],w[k]; i,r=ip(m1); return (exp(lf(m2))/(BF[:,i]*(1-r)+BF[:,i+1]*r)*w*np.interp(m1,M1,H1)).sum(1)/n0
rng=np.random.default_rng(31); O=[e for e in table(OLD) if e['m1'][0]>=EDGE]; lo=sum(log(zf(*[pseudo(log(e['m1'][0]),log(e['m2'][0]),0,(*errs(e)[:3],.1),2000,rng)[j] for j in(0,1,3)])) for e in O); wt=exp(lo-lo.max()); wt/=wt.sum(); print('fall fitted to old heavy events: best',P[np.argmax(wt)],'mean m0 %.0f s %.0f b %.1f'%tuple(wt@P))
z=np.load(S_+'first_Z.npz'); D=[r for r in json.load(open(D_+'first_rows.json')) if len(r)>12]; T={e['name']:e for e in table(NEW)}; L=np.zeros(len(P)); LG=log(z['ZG']+1e-300).sum(0); LN=log(z['ZN']+1e-300).sum(0)
for r in D:
    p=W_+f'pe/{r[0]}.npz'
    if os.path.exists(p): a=np.load(p); x=(np.maximum(a['m1'],a['m2']).astype(float),np.minimum(a['m1'],a['m2']).astype(float),(1+a['z'].astype(float))**1.1)
    else: y=pseudo(log(T[r[0]]['m1'][0]),log(T[r[0]]['m2'][0]),0,(*errs(T[r[0]])[:3],.1),3000,rng); x=(y[0],y[1],y[3])
    L+=log(whole(lambda *a:(zf(*a),),*x)[0]+1e-300)
le=lambda l,w:l.max()+log((exp(l-l.max())*w).sum()); np.savez(S_+'first_fall.npz',L=L,wt=wt,P=P); print('RESULT new heavy events: zone against steep fall %.2f, steep fall against no gap %.2f'%(lme(LG)-le(L,wt),le(L,wt)-lme(LN)))
if 'sims' not in sys.argv: print('RESULT fall done (python fall.py sims draws catalogues from this law too)'); sys.exit()
ED=[errs(e) for e in O if np.isfinite(e['chi'][0])]; c1=np.cumsum(H1*np.gradient(M1)); c1/=c1[-1]; NS=[40,80,160,320]
for tr in 'GF':
    R=[]
    for cat in range(40):
        lg=np.zeros(NL); lF=np.zeros(len(P)); d=rng.integers(NL); q=rng.choice(len(P),p=wt); n=0; o=[]
        if tr=='G': C=cum(G['beta'][d])
        else: y=M2**(P[q,2]+1)/(1+(M2/P[q,0])**P[q,1])*VTG*dl; C=np.concatenate([np.zeros((len(M1),1)),np.cumsum((y[:,1:]+y[:,:-1])/2,1)],1)
        while n<NS[-1]:
            m1=np.interp(rng.random(),c1,M1)
            if m1<30: continue
            row=C[np.argmin(abs(M1-m1))]; tot=np.interp(m1,M2,row)
            while True:
                m2=np.interp(rng.random()*tot,row,M2)
                if tr=='F' or m2<GLO[d] or m2>GHI[d]: break
            s1,s2,rho,sc=ED[rng.integers(len(ED))]; a=rng.normal(size=2); x,y,c,w=pseudo(log(m1)+s1*a[0],log(m2)+s2*(rho*a[0]+np.sqrt(1-rho**2)*a[1]),0,(s1,s2,rho,.1),250,rng); x,y=np.maximum(x,y),np.minimum(x,y)
            if np.median(x)<EDGE: continue
            zg,_,_,_=zvec(x,y,w); lg+=log(zg+1e-300); lF+=log(zf(x,y,w)+1e-300); n+=1
            if n in NS: o.append(lme(lg)-le(lF,wt))
        R.append(o)
    R=np.array(R); print('truth',{'G':'zone','F':'steep fall'}[tr],'ln odds zone/fall:',' | '.join('n=%d med %.1f (%.1f to %.1f) >=3 %.2f <=-3 %.2f'%(n,*np.percentile(R[:,i],[50,5,95]),(R[:,i]>=3).mean(),(R[:,i]<=-3).mean()) for i,n in enumerate(NS)),flush=True)
