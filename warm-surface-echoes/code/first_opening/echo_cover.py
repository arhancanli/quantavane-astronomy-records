import sys; sys.argv=['x','none']; exec(open(__file__.replace('echo_cover','echo_search')).read().replace("__name__=='__main__'","False"))
fam='int+'; NM=names_ok(); P={n:np.load(E+f'data/prep/{n}.npz') for n in NM}; rho={n:json.loads(str(P[n]['rho']))[fam] for n in NM}; T0,Ti,_,_,_=calc(fam,1500,seed=101); gr=GR[fam]; rg=np.random.default_rng(55); N=400; ok=True; A=np.linspace(0,1,201)
for a in (.1,.2):
    LL=0; To=0
    for n in NM:
        B=P[n]['B_'+fam][good(n,fam,P[n])]; z=B[rg.integers(len(B),size=N)]+a*np.exp(2j*np.pi*rg.random(N))[:,None]*P[n]['V_'+fam][rg.integers(NV,size=N)]; To=To+lnL(z,rho[n],pt(P[n],fam),A1[fam]); LL=LL+np.array([lnL(z,rho[n],pt(P[n],fam),x) for x in A])
    u=np.array([ulim(t,Ti,gr) for t in To]); p=np.exp(LL-LL.max(0)); c=np.cumsum(p,0); b=np.array([np.interp(.9,c[:,j]/c[-1,j],A) for j in range(N)]); m=A[LL.argmax(0)]; print('M3 A=%.1f: coverage of the frequentist limit %.3f, of the Bayesian limit %.3f; best fit median %.3f'%(a,np.mean(u>=a),np.mean(b>=a),np.median(m))); ok&=.86<=np.mean(u>=a)<=.94
print('RESULT M3','PASS' if ok else 'FAIL')
