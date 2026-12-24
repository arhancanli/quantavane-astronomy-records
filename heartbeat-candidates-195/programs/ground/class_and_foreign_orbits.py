import sys; MODE=sys.argv[1] if len(sys.argv)>1 else ''
src=open('nights_and_verdicts.py').read().split("if __name__=='__main__':")[0]; sys.argv=['d']+([MODE] if MODE else []); exec(src)
def kv(t,Q,sh=0.):
    """t (n,), Q (m,7) -> (m,n)"""
    P,T,e,w,K,g,K2=[Q[:,i:i+1] for i in range(7)]; m=2*np.pi*(((t[None]-T)/P-sh)%1); E=m+e*np.sin(m)/(1-np.sin(m+e)+np.sin(m))
    for _ in range(10): E=E-(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    c=(np.cos(E)-e)/(1-e*np.cos(E)); s=np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E)); w=np.radians(w); return g+K*(c*np.cos(w)-s*np.sin(w)+e*np.cos(w))
def shifts(t,q): return kv(t,np.repeat(q[None],1000,0),H[:,None])
def err(s,q,e,seed=1): r=np.random.default_rng(seed); Q=q[None]+e[None]*r.normal(size=(200,7)); Q[:,2]=np.clip(Q[:,2],0,.95); return np.hypot(s['s0'],kv(s['t'],Q).std(0))
def fast(s,q,sig):
    n=len(s['t']); sg=SG[int(s['hot'])]; P1=shifts(s['t'],q); x,c=X(s['y']-P1,sig,sg); p=(x<=x[0]+1e-9).mean(); qq=CH.sf(x[0],n); span=np.ptp(P1[0])/np.median(sig) if n>1 else 0
    if qq>=.01 and p<=.02 and n>=2 and span>=3: return 'FOLLOWS'
    if n>=3 and qq<.01 and span>=3:
        xf,_=X(s['y']-P1,sig,None)
        if CH.sf(xf[0],n-1)>=.01 and (xf<=xf[0]+1e-9).mean()<=.02: return 'FOLLOWS, CENTRE MOVED'
    if qq<.001: return 'AGAINST' if n>=2 else 'DOUBT'
    return 'LEANS' if qq>=.01 and p<=.10 else 'SAYS NOTHING'
K=[k for k in S if S[k]['U'] and S[k]['ty']=='SB1']; ne=lambda k:ORB[k]['e']
own=Counter(fast(S[k],ORB[k]['q'],S[k]['s']) for k in K); print('single-lined stars with usable nights',len(K),dict(own))
FR=[k for k in ORB if ORB[k]['ty']!='SB2']; tab={}; A={1:Counter(),2:Counter(),3:Counter()}; T0=time.time()
for k in K:
    c=Counter(); r=np.random.default_rng(int(k)%99991)
    for j in r.choice(len(FR),60,replace=False):
        if FR[j]==k: continue
        q=ORB[FR[j]]['q'].copy(); q[5]=ORB[k]['q'][5]; c[fast(S[k],q,err(S[k],q,ne(FR[j])))]+=1
    tab[k]=c; A[min(3,len(S[k]['t']))].update(c)
for n in A: t=sum(A[n].values()); print('foreign orbits, stars with %s usable nights: '%('1','2','3 or more')[n-1],{v:'%.3f'%(x/t) for v,x in A[n].items()},'own:',dict(Counter(fast(S[k],ORB[k]['q'],S[k]['s']) for k in K if min(3,len(S[k]['t']))==n)))
exp=Counter()
for k in K:
    t=sum(tab[k].values())
    for v,x in tab[k].items(): exp[v]+=x/t
print('expected numbers if EVERY orbit were foreign:',{v:round(x,1) for v,x in exp.items()},'%.0f s'%(time.time()-T0),flush=True)
# slope
def reg(kk,free,rob=False):
    num=den=0.
    for k in kk:
        s=S[k]; x=kep(s['t'],ORB[k]['q'])-ORB[k]['q'][5]; y=s['y']-ORB[k]['q'][5]; w=1/s['s']**2; g=0 if free else 1/SG[int(s['hot'])]**2; W=w.sum()+g; num+=(w*x*y).sum()-(w*x).sum()*(w*y).sum()/W; den+=(w*x*x).sum()-(w*x).sum()**2/W
    return num/den,den**-.5
ag=[k for k in K if fast(S[k],ORB[k]['q'],S[k]['s']) in('AGAINST','DOUBT')]
for n,kk,fr in(('all nights, centre with prior',K,False),('the same without AGAINST and DOUBT',[k for k in K if k not in ag],False),('changes inside each star only',[k for k in K if len(S[k]['t'])>1],True),('the same without AGAINST',[k for k in K if len(S[k]['t'])>1 and k not in ag],True),('changes, without the 3 stars of most weight',None,True)):
    if kk is None:
        w=sorted([k for k in K if len(S[k]['t'])>1],key=lambda k:-1/reg([k],True)[1]**2); kk=w[3:]; print('   heaviest:',[(CAT[k]['tic'],round(reg([k],True)[0],3),round(reg([k],True)[1],3)) for k in w[:6]])
    b,e=reg(kk,fr); r=np.random.default_rng(2); B=[reg([kk[i] for i in r.integers(len(kk),size=len(kk))],fr)[0] for _ in range(2000)]; print('slope, %-44s stars %d nights %d: %.3f +- %.3f (formal %.3f), 95%%: %.3f to %.3f'%(n,len(kk),sum(len(S[k]['t']) for k in kk),b,np.std(B),e,*np.percentile(B,(2.5,97.5))),flush=True)
# share of wrong orbits
eps=.05
def like(s,Pm,sig):
    sg=SG[int(s['hot'])]; C=np.linspace(-4,4,33)*sg; pc=np.exp(-.5*(C/sg)**2); pc/=pc.sum(); d=s['y'][None,None]-Pm[:,None]-C[None,:,None]; b2=sig**2+900; l=(1-eps)*np.exp(-.5*(d/sig)**2)/sig+eps*np.exp(-.5*d*d/b2)/b2**.5; return (np.exp(np.log(l).sum(-1))*pc[None]).sum(-1)
def pair(k,o=None):
    s=S[k]; q=(o or ORB[k]['q']) if not isinstance(o,np.ndarray) else o; return like(s,kv(s['t'],q[None]),s['s'] if o is None else err(s,q,ORB[k]['e']))[0]
L0={}
r=np.random.default_rng(12)
for k in K:
    m=[]
    for j in r.choice(len(FR),60,replace=False):
        q=ORB[FR[j]]['q'].copy(); q[5]=ORB[k]['q'][5]; Q=np.repeat(q[None],6,0); Q[:,1]+=r.random(6)*q[0]; m+=list(like(S[k],kv(S[k]['t'],Q),S[k]['s0']))
    L0[k]=np.mean(m)
L1={k:pair(k) for k in K}; W=np.linspace(0,1,501)
def post(l1,l0): L=np.array([np.log((1-w)*l1+w*l0).sum() for w in W]); p=np.exp(L-L.max()); p/=p.sum(); c=np.cumsum(p); return W[p.argmax()],W[np.searchsorted(c,.5)],W[np.searchsorted(c,.16)],W[np.searchsorted(c,.84)],W[np.searchsorted(c,.95)]
a1,a0=np.array([L1[k] for k in K]),np.array([L0[k] for k in K]); print('share of wrong orbits, single-lined: best %.3f middle %.3f (%.3f to %.3f), 95%% below %.3f'%post(a1,a0)); print('   stars whose nights prefer a foreign orbit by more than 3:',[(CAT[k]['tic'],round(float(L0[k]/L1[k]),1)) for k in K if L0[k]>3*L1[k]],'; stars that favour their own orbit by more than 3: %d, 20: %d, 100: %d'%((a1>3*a0).sum(),(a1>20*a0).sum(),(a1>100*a0).sum()))
T=[]
for i in range(40):
    r=np.random.default_rng(100+i); l=a1.copy(); bad=r.random(len(K))<.10
    for j in np.where(bad)[0]: k=K[j]; f=FR[r.integers(len(FR))]; q=ORB[f]['q'].copy(); q[5]=ORB[k]['q'][5]; q[1]+=r.random()*q[0]; l[j]=like(S[k],kv(S[k]['t'],q[None]),err(S[k],q,ne(f)))[0]
    T.append((bad.mean(),post(l,a0)[1]))
T=np.array(T); print('test, 10 per cent made wrong on purpose (40 times): put in %.3f, found %.3f +- %.3f'%(T[:,0].mean(),T[:,1].mean(),T[:,1].std())); pickle.dump(dict(L1=L1,L0=L0,tab=tab),open('class%s.pkl'%MODE,'wb')); print('END')
