# after the opening: control 3 (hinge error injected), the step each model asks for, the needed tie between telescopes, the selection correction of DES
import sys,os,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from de1 import *
bao=BAO(); p=Pred(bao,'spa',n=120000,seed=11,keep=40000); raw={k:load(k) for k in('dov','pp','des5','ppfix')}
near=np.array([5,18,50,51,56,57,61,62,63,64,65,66,150])
def mk(k,sel,own=True,dm=0,extra=None):
    z,zh,m,C,g,_=raw[k]; q=sel(g); m=m+dm*np.isin(g,near); C2=C[np.ix_(q,q)]
    if extra is not None: C2=C2+extra(g[q])
    return SN(z[q],zh[q],m[q],C2,g[q] if own else 0*g[q])
al=lambda g:g>-1
# control 3: constant universes, nearby supernovae 0.04 mag too bright or too faint, Dovekie
U=mk('dov',al,False); T=mk('dov',al,True); P,DM=p.s[0]; g=np.random.default_rng(3); k=600
for e in(0,-.04,.04):
    r=[]
    for S,own in((U,False),(T,True)):
        d=mk('dov',al,own,dm=e).b-S.b; w,v=np.linalg.eigh(S.F); L=v*np.sqrt(np.clip(w,0,None)); g=np.random.default_rng(3); x=S.x(DM[g.integers(0,len(DM),k)]); r.append(p.score(S,(x@S.F).T+L@g.standard_normal((61,k))+d[:,None]))
    print('control 3, constant universe, nearby shifted by %+.2f mag: usual list median S %+.2f P(S>2.3) %.3f | telescope by telescope median %+.2f P(S>2.3) %.3f'%(e,np.median(r[0]),(r[0]>2.3).mean(),np.median(r[1]),(r[1]>2.3).mean()),flush=True)
# step nearby minus distant zero points, given DESI+CMB (posterior mean over samples weighted with the supernovae)
def step(k,de):
    z,zh,m,C,gr,_=raw[k]; import scipy.linalg as sl; n=np.isin(gr,near); G=np.stack([n,~n],1).astype(float); L=np.linalg.cholesky(C); W=sl.solve_triangular(L,G,lower=True); P,DM=p.s[de]; S=SN(z,zh,m,C,n.astype(int)); w=-.5*S.chi2(DM); w=np.exp(w-w.max()); w/=w.sum(); i=np.random.default_rng(1).choice(len(w),600,p=w)
    y=m-5*np.log10(1+zh)-25-S.lr; R=sl.solve_triangular(L,y[:,None]-(S.x(DM[i])@S.W.T).T,lower=True); H=np.linalg.inv(W.T@W); a=H@(W.T@R); d=a[0]-a[1]; return d.mean(),np.sqrt(d.var()+H[0,0]+H[1,1]-2*H[0,1]),n.sum(),(~n).sum()
for k in raw:
    print('step nearby-distant in',k,' '.join('%s %+.1f +- %.1f mmag'%(t,1e3*s[0],1e3*s[1]) for t,s in(('constant',step(k,0)),('changing',step(k,1)))),'n',step(k,0)[2:],flush=True)
# how tightly must nearby and distant telescopes be tied: a common error of the step added to the covariance
for k in('dov','pp'):
    print('S of',k,'as published with an extra step error of',' '.join('%g mmag: %+.2f;'%(1e3*s,p.score(mk(k,al,False,extra=lambda g,s=s:s**2*np.outer(np.isin(g,near),np.isin(g,near))))[0]) for s in(0,.005,.01,.02,.04,.1,1)),flush=True)
# selection correction of DES: scale it by s inside DES
L=[l.split() for l in open(B+'gh/dov/DES-Dovekie_Metadata.csv') if l.strip() and l[0]!='#']; h=L[0]; L=L[1:]; z,zh,m,C,gr,_=raw['dov']; key={(round(float(r[h.index('zHD')]),5),round(float(r[h.index('MU')]),3)):float(r[h.index('biasCor_mu')]) for r in L}; bc=np.array([key.get((round(a,5),round(b,3)),np.nan) for a,b in zip(z,m)]); q=gr==10
print('selection corrections matched',np.isfinite(bc[q]).sum(),'of',q.sum(),'mean by z',' '.join('%.1f:%+.3f'%(x,np.nanmean(bc[q&(abs(z-x)<.05)])) for x in(.2,.4,.6,.8,1.)))
if np.isfinite(bc[q]).mean()>.98:
    bc=np.nan_to_num(bc); Q=mk('pp',lambda g:g!=10)
    print('S (all) if the DES correction is scaled by',' '.join('%.2f: %+.2f;'%(s,p.score(add(SN(z[q],zh[q],m[q]+(1-s)*bc[q],C[np.ix_(q,q)],gr[q]),Q))[0]) for s in(.5,.7,.8,.9,1,1.1,1.2,1.3,1.5)))
    D0=SN(z[q],zh[q],m[q],C[np.ix_(q,q)],gr[q]); sl_=[ (s,) for s in (0,)]
# a tilt inside every telescope that would be needed: magnitude per unit ln(1+z)
Q=mk('pp',lambda g:g!=10); D=mk('dov',lambda g:g==10); tb=5/np.log(10)*0+np.interp(UN,UN,UN)
for t in(-.1,-.05,-.03,.03,.05,.1): 
    A=add(D,Q); A.b=A.b+A.F@(t*UN); print('tilt %+.2f mag per ln(1+z) in all telescopes: S %+.2f'%(t,p.score(A)[0]))
print('RESULT extra1 done')
