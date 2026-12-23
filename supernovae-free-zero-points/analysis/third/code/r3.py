import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refl import *; import time; t0=time.time(); say=lambda *a:print(*a,flush=True)
D=load('dov'); Q=load('pp'); F=load('ppfix'); E=load('des5'); nd=D['g']==10; nq=Q['g']!=10; g=Q['g']; ne=E['g']==10
p1=Post('spa',1); p0=Post('spa',0); d1=Post('desi',1); d0=Post('desi',0); S2=lambda s:'spa %+.2f desi %+.2f'%(score(p1,p0,s),score(d1,d0,s))
T=g.copy()
for v,k in((15,[15,150]),(61,[61,62,63,64,65,66]),(51,[51,57]),(100,[100,101,106])): T[np.isin(g,k)]=v
DES=mk(D,nd); O=mk(Q,nq,g); A=Sum(DES,O); OT=mk(Q,nq,T); AT=Sum(DES,OT)
# ---- six variants of the rule with codes and with real telescopes (after opening)
sp=~np.isin(g,[100,101,106])
for nm,l in(('codes',g),('real telescopes',T)):
    say('VARIANTS',nm,'| primary',S2(Sum(DES,mk(Q,nq,l))),'| Hoyt',S2(Sum(DES,mk(F,nq,l))),'| old DES',S2(Sum(mk(E,ne),mk(Q,nq,l))),'| no HST',S2(Sum(DES,mk(Q,nq&sp,l))),'| Pantheon+ alone',S2(mk(Q,None,l)),'| Hoyt, others only',S2(mk(F,nq,l)))
PF=np.isin(g,[15,150]); say('PS1+Foundation one zero point: ',S2(mk(Q,PF)),'| Hoyt',S2(mk(F,PF)),'| Foundation z',np.round(np.percentile(Q['z'][g==150],[0,50,100]),3),'PS1 z',np.round(np.percentile(Q['z'][g==15],[0,50,100]),3))
s=mk(Q,PF); a=best('spa',s,0); b=best('spa',s,1); say('PS1+Foundation with DESI+CMB dchi2 %.2f = %.2f sigma w0 %.2f wa %.2f'%(a[0]-b[0],sig(a[0]-b[0]),b[1][3],b[1][4]))
a=best('spa',AT,0); b=best('spa',AT,1); say('ALL real telescopes with DESI+CMB dchi2 %.2f = %.2f sigma w0 %.2f wa %.2f'%(a[0]-b[0],sig(a[0]-b[0]),b[1][3],b[1][4]))
# ---- cross covariance: effect inside Pantheon+ of dropping the blocks between DES and the others / between all codes
C=Q['C'].copy(); C[np.ix_(~nq,nq)]=0; C[np.ix_(nq,~nq)]=0; q=dict(Q,C=C); say('Pantheon+ by code: full matrix',S2(mk(Q,None,g)),'| no covariance DES-others',S2(mk(q,None,g))); C=Q['C']*(g[:,None]==g[None]); say('| none between codes',S2(mk(dict(Q,C=C),None,g)))
# ---- priors
B=[('DESI box',None),('w0 -1.5..0.5, wa -2..1',lambda a,b:1.*((a>=-1.5)&(a<=.5)&(b>=-2)&(b<=1))),('w0 -1.25..-0.75, wa -1..1',lambda a,b:1.*((a>=-1.25)&(a<=-.75)&(abs(b)<=1))),('w0 -1.1..-0.9, wa -0.4..0.4',lambda a,b:1.*((a>=-1.101)&(a<=-.899)&(abs(b)<=.401))),('no phantom: w0>=-1, w0+wa>=-1',lambda a,b:1.*((a>=-1-1e-9)&(a+b>=-1-1e-9)))]+[('Gaussian about -1,0: widths %.2f %.2f'%(s,3*s),(lambda s:lambda a,b:np.exp(-.5*((a+1)/s)**2-.5*(b/3/s)**2))(s)) for s in(.05,.1,.2,.4,.8)]
for nm,f in B:
    y=Post('spa',1,prior=f,dw=.01,da=.04) if f else p1; l=A.lnL(y.x); say('PRIOR %-42s S codes %+.2f real telescopes %+.2f | DESI+CMB mean %s'%(nm,score(y,p0,A),score(y,p0,AT),np.round(y.mean()[0],2)))
# ---- plain likelihood comparison at fixed points
def x_at(c,w0,wa): return min(((lambda o:(o[0],o[1]))(best2(c,w0,wa)),),key=lambda t:t[0])
from scipy.optimize import least_squares
def best2(c,w0,wa):
    m,C=CMB[c]; Li=np.linalg.inv(np.linalg.cholesky(C)); f=lambda p:(lambda P:(lambda o:np.r_[bao(P,o[0],o[1])[0],Li@(np.array([o[2][0],P[0,0],P[0,1]])-m)])(dist(P)))(np.array([[p[0]*.0224,p[1]*.141,p[2]*68,w0,wa]])); q=least_squares(f,[1,1,1.],x_scale=[.01,.02,.02],xtol=1e-12); return 2*q.cost,np.array([[q.x[0]*.0224,q.x[1]*.141,q.x[2]*68,w0,wa]])
c0,P0=best2('spa',-1,0)
for w0,wa in((-1,0),(-.552,-1.266),(-.42,-1.75),(-.752,-.86),(-.838,-.62),(-.835,-.538),(-.90,-.34),(-.785,-.43)):
    c1,P1=best2('spa',w0,wa); x=shape(dist(P1)[0]); say('POINT w0 %.3f wa %.2f: DESI+CMB chi2 %+.2f, supernovae chi2 against constant: codes %+.2f real telescopes %+.2f PS1+Found %+.2f DES %+.2f | all three %+.2f'%(w0,wa,c1-c0,*[2*(u.lnL(shape(dist(P0)[0]))-u.lnL(x))[0] for u in(A,AT,s,DES)],c1-c0+2*(A.lnL(shape(dist(P0)[0]))-A.lnL(x))[0]))
# ---- mocks, 3000 each
N=3000; r=np.random.default_rng(2026)
def draw(p,n): return p.x[r.choice(len(p.w),n,p=p.w/p.w.sum())]
def fixed(w0,wa,n): return np.repeat(shape(dist(best2('spa',w0,wa)[1])[0]),n,0)
su=mk(D); 
for nm,sn in(('20 codes',A),('real telescopes',AT),('others alone, codes',O),('others alone, real',OT)):
    ob=score(p1,p0,sn)
    for t,X in(('constant',draw(p0,N)),('changing, DESI+CMB spread',draw(p1,N)),('changing, DESI+CMB best -0.55 -1.27',fixed(-.552,-1.266,N)),('changing, DESI -0.42 -1.75',fixed(-.42,-1.75,N)),('changing, with Pantheon+ -0.84 -0.62',fixed(-.838,-.62,N)),('changing, with DES -0.75 -0.86',fixed(-.752,-.86,N)),('changing, with Dovekie -0.84 -0.54',fixed(-.835,-.538,N))):
        m=mocks(p1,p0,sn,X,int(r.integers(1e9))); say('MOCK %-20s obs %+.2f | %-38s median %+.2f  P(S<=obs) %.4f  P(S<=-3.1) %.4f P(S<=-2.3) %.3f P(S>=2.3) %.3f'%(nm,ob,t,np.median(m),(m<=ob).mean(),(m<=-3.1).mean(),(m<=-2.3).mean(),(m>=2.3).mean()))
        if nm[0]=='2' and t in('constant','changing, DESI+CMB spread'): np.save(HERE+'/data/mock_%s.npy'%t[:8],m)
# ---- calibration error 0.04 mag in constant universes: projected data shift b += W' P e
def shift(sn_parts):  # list of (dict, sel, lab, error vector)
    tot=0
    for d,k,l,e in sn_parts:
        s=mk(d,k,l); y=sl.solve_triangular(s.L,np.concatenate([s.Z,s.W,e[k][:,None]],1),lower=True); q,_=np.linalg.qr(y[:,:s.ng]); y=y-q@(q.T@y); tot=tot+y[:,s.ng:-1].T@y[:,-1]
    return tot
def mocks_shift(sn,X,b,seed): sn2=object.__new__(Sum); sn2.F=sn.F; e,v=np.linalg.eigh(sn.F); k=e>1e-10*e.max(); dx=(v[:,k]/e[k])@(v[:,k].T@b); return mocks(p1,p0,sn,X+dx,seed)
near=.04*(Q['z']<.1); neard=.04*(D['z']<.1)*(D['g']!=10); u=lambda z:.04*np.log1p(z)/np.log(2); X=draw(p0,N); one=0*g
for nm,sn,parts in(('nearby +0.04, usual Dovekie list',mk(D),[(D,np.ones(len(nd),bool),0*D['g'],neard)]),('nearby +0.04, 20 codes',A,[(Q,nq,g,near)]),('nearby +0.04, real telescopes (Foundation against PS1)',AT,[(Q,nq,T,near)]),('drift +0.04 from z 0 to 1 in all telescopes, 20 codes',A,[(D,nd,one[:1]*0 if 0 else 0*D['g'],u(D['z'])),(Q,nq,g,u(Q['z']))]),('drift -0.04, 20 codes',A,[(D,nd,0*D['g'],-u(D['z'])),(Q,nq,g,-u(Q['z']))]),('drift -0.04 in DES only, 20 codes',A,[(D,nd,0*D['g'],-u(D['z']))]),('drift -0.04, real telescopes',AT,[(D,nd,0*D['g'],-u(D['z'])),(Q,nq,T,-u(Q['z']))])):
    b=shift(parts); m=mocks_shift(sn,X,b,int(r.integers(1e9))); say('CALIB constant universe, %-55s median %+.2f P(S<=-3.1) %.3f P(S>=2.3) %.3f'%(nm,np.median(m),(m<=-3.1).mean(),(m>=2.3).mean()))
say('RESULT r3 done %.0f s'%(time.time()-t0))
