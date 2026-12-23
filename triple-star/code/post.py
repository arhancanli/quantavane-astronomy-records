import sys; sys.argv=['joint.py','1']; exec(open('code/joint.py').read().split("if __name__=='__main__':\n    n=int")[0])
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
print('events rms etc'); res={}
for sg in (1,-1):
    try: Z=np.load(f'data/chain_{sg}.npz')
    except Exception: continue
    C=Z['C'];L=Z['L']; n=len(C)//2; X=C[n:].reshape(-1,C.shape[2]); l=L[n:].ravel(); print('SIGN',sg,'steps',len(C)*10,'max lnp %.1f'%L.max(),'half-chain medians',[round(np.median(L[len(L)*k//4:len(L)*(k+1)//4]),1) for k in range(4)]); b=C.reshape(-1,C.shape[2])[L.ravel().argmax()]; p=lnp(b,sg,True); print('   parts',{k:round(float(v),1) for k,v in p.items()},'npts',{s:len(EV[s][0]) for s in EV}); res[sg]=(X,b,L.max())
    D=[setup(x) for x in X[np.random.default_rng(0).choice(len(X),1500)]]
    for k in ['MA','MB','MC','RA','RC','P','T','ec','om','cosi','cin','fC','dOm','ljit','ao','ai','aA','aAB']: v=np.array([d[k] for d in D]); print('   %-5s %.5f +- %.5f  (%.4f .. %.4f)'%(k,np.median(v),v.std(),*np.percentile(v,[2.5,97.5])),end='\n' if k in('MC','P','cosi','ljit','aAB') else ' |')
def dips(d,sg,t0,t1,fr):
    """list of eclipse minima/first/last contact for conj type fr (True=third star in front)"""
    out=[]; n0=int(np.floor((t0-d['T'])/d['P'])); 
    for n in range(n0,n0+int((t1-t0)/d['P'])+3):
        g=np.linspace(0,d['P'],400)+d['T']+n*d['P']; x,y,z=sky(d,g,sg)
        if fr: c=d['T']+n*d['P']
        else:
            k=np.nonzero((np.diff(np.sign(x))!=0)&(z[:-1]<0))[0]; 
            if not len(k): continue
            c=g[k[0]]
        if not t0<c<t1: continue
        t=np.arange(c-.6,c+.6,1/288.); f=flux(d,t,sg); x,y,z=sky(d,t,sg); 
        if f.min()<-1e-5: k=np.nonzero(f<-1e-5)[0]; mid=np.average(t[f<.5*f.min()]); out.append((t[f.argmin()],t[k[0]],t[k[-1]],-f.min(),mid,c))
        else: out.append((np.nan,)*5+(c,))
    return np.array(out)
if 1 in res:
    X,b,_=res[1]; rng=np.random.default_rng(1); S=X[rng.choice(len(X),250)]
    for fr in (True,False):
        print('THIRD STAR','IN FRONT' if fr else 'BEHIND')
        A=[dips(setup(x),1,1600,4620,fr) for x in S]; m=min(len(a) for a in A); A=np.array([a[:m] for a in A]); 
        for j in range(m):
            q=np.nanmedian(A[:,j],0); s=np.nanstd(A[:,j],0); 
            if (fr and (q[5]>4080 or abs(q[5]-3094.5)<2)) or (not fr and (q[5]>4300 or min(abs(q[5]-x0) for x0 in (1657,2355.3,3131,3830))<4)): print('  min %.3f+-%.3f start %.3f+-%.3f end %.3f+-%.3f depth %.4f+-%.4f half-depth centre %.3f+-%.3f | centre-of-mass conj %.3f+-%.3f | no-eclipse frac %.2f'%(q[0],s[0],q[1],s[1],q[2],s[2],q[3],s[3],q[4],s[4],q[5],s[5],np.mean(np.isnan(A[:,j,0]))))
fig,ax=plt.subplots(1,4,figsize=(20,5))
for a,s in zip(ax,(65,101,38,13)):
    T,F,E=EV[s]; a.errorbar(T,F*100,E*100,fmt='k.',ms=3,lw=.5); g=np.linspace(T[0],T[-1],400)
    for sg,c in ((1,'r'),(-1,'b')):
        if sg in res: a.plot(g,100*flux(setup(res[sg][1]),g,sg),c,label='prograde' if sg>0 else 'retrograde')
    if 1 in res:
        for x in res[1][0][np.random.default_rng(2).choice(len(res[1][0]),25)]: a.plot(g,100*flux(setup(x),g,1),'r',lw=.3,alpha=.4)
    a.set_title(f'S{s}'+(' (not fitted, only predicted)' if s==13 else '')); a.legend(); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig('plots/joint_421.png',dpi=60)
