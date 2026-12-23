"""Third program: null hypotheses with the galaxy map, chance in artificial skies, depth.
Names: P_uniform printed vector; P_map the same with the map inside; N0 ordinary universe; N1a map inside, ordinary flow from outside; N1a_half the same with half the map; N1b map with its published external flow, +- 23; N1c the same with the ordinary width"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *
t=pd.read_pickle(B+'work/sample.pkl'); G=np.load(B+'work/grid.npy')
g=np.linspace(-20000,20000,129); gg=np.stack(np.meshgrid(g,g,g,indexing='ij'),-1); ok=np.isfinite(G[...,0])&((gg**2).sum(-1)<=20000**2); inmean=SG.T@G[ok].mean(0)-VEXT; print('mean flow of the inside part over the 200 sphere, galactic',inmean.round(0),'along printed %.0f'%(inmean@AX))
def hyp(s,eps=.15):
    tot,inn,_=mapv(s,G); Ce=cov_ext(s.n,s.r,200.); nn=s.n@s.n.T; e1=cov_ext(np.array([[1.,0,0]]),np.array([0.]),200.)[0,0]; res=eps*(s.L-Ce); shear=Ce-e1*nn
    P=s.printed(); H=dict(P_uniform=P,P_map=(inn+s.n@(VW-inmean),36**2*nn+shear+res),N0=(0*tot,s.L),N1a=(inn,Ce+res),N1a_half=(.5*inn,Ce+res),N1b=(tot,23**2*nn+shear+res),N1c=(tot,Ce+res)); return {k:s.ll(*v) for k,v in H.items()},H
def rep(tag,q,**k):
    s=Sky(q,**k)
    for eps in ((.15,) if tag!='main 867' else (0.,.15,.3)):
        l,H=hyp(s,eps); best=max(l['P_uniform'],l['P_map']); print('%-24s eps %.2f n %4d '%(tag,eps,len(q))+' '.join('%s %.2f'%(k,v-l['N0']) for k,v in l.items())+' || lnB P_uniform over N1a %.2f N1b %.2f N1c %.2f ; P_map over N1a %.2f N1b %.2f N1c %.2f'%(*[l['P_uniform']-l[k] for k in ('N1a','N1b','N1c')],*[l['P_map']-l[k] for k in ('N1a','N1b','N1c')]),flush=True)
    return s,H
A=main(t); s,_=rep('main 867',A); C=main(t,src=('z_gal','hsf','csp','z_snid','z_nonSEDm','z_SEDm')); rep('all sources 1185',C,grp=C.sv.where(C.src.isin(['z_gal','hsf','csp']),C.src.where(C.src=='z_snid','z_oth'))); rep('without ZTF',main(t,sv=('HSF','CSP'))); rep('ZTF',main(t,sv=('ZTF',))); rep('beyond 100 Mpc/h',main(t,lo=.0338)); rep('inside 100',main(t,hi=.0338))
# external flow after the map, with its ordinary expectation
_,H=hyp(s); tot,inn,_=mapv(s,G); Ce=cov_ext(s.n,s.r,200.); e1=cov_ext(np.array([[1.,0,0]]),np.array([0.]),200.)[0,0]
for nm,b in (('map as published',1.),('map at half strength',.5),('no map',0.)):
    y=s.y+s.F*b*inn; U,V=s.vec(s.n,.15*(s.L-Ce)+Ce-e1*s.n@s.n.T,y=y); a=U@AX; e=np.sqrt(AX@V@AX); print('external flow, %s: vector'%nm,U.round(0),'+-',np.sqrt(np.diag(V)).round(0),'along printed %.0f +- %.0f; ordinary expectation 0 +- %.0f -> %.1f sigma; against Vext 154 +- 23 -> %.1f sigma; chi2 (3) against 0 %.1f, against Vext %.1f'%(a,e,np.sqrt(e1),a/np.hypot(e,np.sqrt(e1)),(a-154)/np.hypot(e,23),U@np.linalg.solve(V+e1*np.eye(3),U),(U-VEXT)@np.linalg.solve(V+23**2*np.eye(3),U-VEXT)))
# chance: skies drawn from each null, same statistic (printed against N0) and same speed
Z=s.basis(); mP,CP=s.printed(); CA=Z.T@(s.FF*CP+s.cN())@Z; CBm=Z.T@(s.FF*s.L+s.cN())@Z; IA,IB=np.linalg.inv(CA),np.linalg.inv(CBm); k0=.5*(np.linalg.slogdet(CBm)[1]-np.linalg.slogdet(CA)[1]); mA=-Z.T@(s.F*mP); s.sphere(); W=(s.w@AX); rg=np.random.default_rng(11); HB=np.arange(-600,801,25); HO=[]
def stat(Y): E=Y-mA[:,None]; return -.5*(E*(IA@E)).sum(0)+.5*(Y*(IB@Y)).sum(0)+k0
real=stat((Z.T@s.y)[:,None])[0]; rs=W@s.y; print('check lnB',real.round(2),'speed',rs.round(0))
for nm in ('N0','N1a','N1a_half','N1b','N1c'):
    m,Cv=H[nm]; L=np.linalg.cholesky(Z.T@(s.FF*Cv+s.cN())@Z+1e-12*np.eye(Z.shape[1])); Y=(-Z.T@(s.F*m))[:,None]+L@rg.standard_normal((Z.shape[1],20000)); b=stat(Y); sp=(Z.T@W)@Y; print('chance in 20000 skies of %-8s: lnB>=real %.4f  speed>=real %.4f  mean speed %.0f scatter %.0f'%(nm,(b>=real).mean(),(sp>=rs).mean(),sp.mean(),sp.std()),flush=True); HO.append(np.histogram(sp,HB)[0])
pd.DataFrame(dict(speed_from=HB[:-1],speed_to=HB[1:],**dict(zip(('N0','N1a','N1a_half','N1b','N1c'),HO)))).to_csv(B+'data/null_speeds.csv',index=False)
# depth
ct=s.n@AX; wt=-(W*s.F*ct); o=np.argsort(s.r); cw=np.cumsum(wt[o])/wt.sum(); print('response of the sphere estimate to a uniform flow, by distance: half inside %.0f Mpc/h, 16-84: %.0f to %.0f'%tuple(np.interp([.5,.16,.84],cw,s.r[o]))); w=(s.F**2/(s.out+(300*s.F)**2)); i=np.cumsum(w[o])/w.sum(); print('information (random only): half inside %.0f Mpc/h; share beyond 100: %.2f, 120: %.2f, 150: %.2f; numbers beyond 100,120,150:'%(np.interp(.5,i,s.r[o]),*[w[s.r>x].sum()/w.sum() for x in (100,120,150)]),[int((s.r>x).sum()) for x in (100,120,150)])
zd=lambda d: float(np.interp(d,chi,zz))
for a,b in ((44,100),(100,200),(120,200),(150,200),(200,290),(100,290)):
    q=main(t,lo=max(zd(a),.015),hi=zd(b)); k=Sky(q); U,E,_=k.sphere(); x,V=k.vec((k.n@AX)[:,None],0*k.L); y,Vy=k.vec((k.n@AX)[:,None],k.L-varU(200)*k.n@k.n.T*0); print('%d to %d Mpc/h n %4d lnB %5.2f sphere along %4.0f +- %3.0f | flow of the shell along printed %4.0f +- %3.0f (random only), +- %.0f with ordinary flows'%(a,b,len(q),k.lnB(),U@AX,np.sqrt(AX@E@AX),x[0],np.sqrt(V[0,0]),np.sqrt(Vy[0,0])),flush=True)
print('RESULT third_nulls done')
