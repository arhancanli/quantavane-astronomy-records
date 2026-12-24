"""Expected correlations from the invented curves, against the measured ones; with and without the flare visit; and the honest error of program 1."""
import os,sys,json,pickle; C2=os.path.dirname(os.path.abspath(__file__))+'/'; sys.dont_write_bytecode=True; sys.path[:0]=[C2,C2+'../code/']; os.chdir(C2+'..')
import numpy as np, ry3_fit as F, ry3_run as R
S=json.load(open(C2+'sim.json')); CM=json.load(open(C2+'compare.json'))['A']; VI=F.VIS; rs=np.random.default_rng(1)
for g,nm in ((0,'CH4|0.06|1.5'),(1,'CO2|0.01|1')):
    A=CM[nm]; A3=A['P3L']
    print('==',nm,'realisations',len(S))
    for p,pn in ((4,'e'),(1,'b')):
        Q={t:np.array([[r.get(f'{t}|{v}|{p}',[np.nan]*2)[g] for v in VI] for r in S]) for t in('P1','P2','P3')}; name={'P1':'P1','P2':'P2','P3':'P3L'}
        print(' planet',pn,'noise-only scatter of a visit:',{t:'%.2f mean %+.3f'%(np.nanstd(q),np.nanmean(q)) for t,q in Q.items()},'| real scatter of visits:',{t:'%.2f'%np.nanstd([A[name[t]].get(f'{v}|{p}',np.nan) for v in VI],ddof=1) for t in Q})
        for a,b in (('P1','P2'),('P1','P3'),('P2','P3')):
            x,y=Q[a],Q[b]; ok=np.isfinite(x)&np.isfinite(y); c=np.cov(x[ok],y[ok]); rn=c[0,1]/np.sqrt(c[0,0]*c[1,1]); vs=[i for i,v in enumerate(VI) if f'{v}|{p}' in A[name[a]] and f'{v}|{p}' in A[name[b]]]; ra=np.array([A[name[a]][f'{VI[i]}|{p}'] for i in vs]); rb=np.array([A[name[b]][f'{VI[i]}|{p}'] for i in vs]); fl=np.array([VI[i]!='06456001' for i in vs])
            tau2=max(0,.5*(ra[fl].var(ddof=1)+rb[fl].var(ddof=1))-.5*(c[0,0]+c[1,1])); re_=(tau2+c[0,1])/np.sqrt((tau2+c[0,0])*(tau2+c[1,1]))
            # spread of the correlation of one real-sized sample
            z=[]
            for _ in range(2000):
                k=rs.integers(0,len(S)); s=rs.normal(0,tau2**.5,len(vs)); xx=x[k][vs]+s; yy=y[k][vs]+s; m=np.isfinite(xx)&np.isfinite(yy); z.append(np.corrcoef(xx[m],yy[m])[0,1])
            print('   %s %s: noise alone r %.2f; common real scatter %.2f -> expected %.2f (95%% of samples above %.2f); measured all %.2f, without 6456-001 %.2f'%(a,b,rn,tau2**.5,re_,np.quantile(z,.05),np.corrcoef(ra,rb)[0,1],np.corrcoef(ra[fl],rb[fl])[0,1]))
# who is off at 6456-001, and the means without it
for nm in ('CH4|0.06|1.5','CO2|0.01|1'):
    A=CM[nm]; print('==',nm,'means without the flare visit 6456-001')
    for t in ('P3L','P1','P1short','P2','DEP'):
        e=np.array([[A[t].get(f'{v}|4',np.nan),v.startswith('01331')] for v in VI if v!='06456001']); e=e[np.isfinite(e[:,0])]; o=e[:,1]==1; f=lambda x:(x.mean(),x.std(ddof=1)/len(x)**.5); a,b=f(e[o,0]),f(e[~o,0]); print('   %-8s old %+.2f+-%.2f new %+.2f+-%.2f (%d) old-new %+.2f+-%.2f = %.1f sigma'%(t,*a,*b,(~o).sum(),a[0]-b[0],np.hypot(a[1],b[1]),(a[0]-b[0])/np.hypot(a[1],b[1])))
# program 1 weights (its Gaussian-process covariance): amplitude per visit, scatter against formal error
SP=json.load(open(C2+'compare.json')); sp,er=SP['spec'],SP['err']; l=np.log(R.WL); K=np.exp(-(l[:,None]-l[None])**2/2/.17**2)*(75**2+34**2+19**2)+1e6
for n in (R.CH,R.CHc,R.CO,R.COs):
    T=R.TT[n]; print('==',n,'with the weights of program 1 (its star model), per visit, then the scatter between visits')
    for t in ('P1','P1short','P3','P2'):
        a=[];s=[]
        for v in VI:
            k=f'{v}|4'
            if k not in sp[t]: a.append(np.nan); s.append(np.nan); continue
            Ci=np.linalg.inv(K+np.diag(np.array(er[t][k])**2*1.07**2)); q=T@Ci@T; a.append(T@Ci@np.array(sp[t][k])/q); s.append(q**-.5)
        a=np.array(a);s=np.array(s); 
        for lab,I in (('old',range(4)),('new',range(4,19)),('new without 6456-001',range(5,19))):
            I=[i for i in I if np.isfinite(a[i])]; m,e,tau,se,ex,_=R.re_mean(a[I],np.diag(s[I]**2)); w=1/s[I]**2; print('   %-8s %-20s formal %+.2f+-%.2f, chi2 %.0f/%d; with scatter %+.2f+-%.2f, A=1 excluded %.1f, seen %.1f'%(t,lab,(a[I]*w).sum()/w.sum(),w.sum()**-.5,((a[I]-(a[I]*w).sum()/w.sum())**2*w).sum(),len(I)-1,m,e,ex,se))
print('RESULT expectation')
