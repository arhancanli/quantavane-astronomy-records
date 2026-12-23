# made for the paper, after the opening: contours, binned residuals, mocks for the weak change, both selection corrections off, compressed likelihood, list of light curves
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refl import *; import time,csv; t0=time.time(); say=lambda *a:print(*a,flush=True)
OUT=os.path.join(os.path.dirname(os.path.dirname(HERE)),'tables','')
def write(f,h,rows): 
    with open(OUT+f,'w',newline='') as o: w=csv.writer(o,lineterminator='\n'); w.writerow(h); w.writerows(rows)
    say('wrote',f,len(rows))
D=load('dov'); Q=load('pp'); nd=D['g']==10; nq=Q['g']!=10; g=Q['g']; T=g.copy()
for v,k in((15,[15,150]),(61,[61,62,63,64,65,66]),(51,[51,57]),(100,[100,101,106])): T[np.isin(g,k)]=v
NAME={1:'SDSS',4:'SNLS',5:'CSP',10:'DES',15:'PS1MD',18:'CNIa0.02',50:'LOWZ/JRK07',51:'LOSS1',56:'SOUSA',57:'LOSS2',61:'CFA1',62:'CFA2',63:'CFA3S',64:'CFA3K',65:'CFA4p2',66:'CFA4p3',100:'HST',101:'SNAP',106:'CANDELS',150:'FOUND'}
p1=Post('spa',1); p0=Post('spa',0); d1=Post('desi',1); d0=Post('desi',0); say('posteriors %.0f s'%(time.time()-t0))
DES=mk(D,nd); O=mk(Q,nq,g); A=Sum(DES,O); OT=mk(Q,nq,T); AT=Sum(DES,OT); S=score(p1,p0,A); say('S codes %.3f telescopes %.3f'%(S,score(p1,p0,AT)))
near=((D['z']<.1)&~nd).astype(int); s=mk(D,None,near); say('Dovekie list with one free step near/far: S spa %+.2f desi %+.2f ; ln B of DESI+CMB alone spa %+.2f desi %+.2f'%(score(p1,p0,s),score(d1,d0,s),p1.lnZ-p0.lnZ,d1.lnZ-d0.lnZ))
s=mk(D); q=mk(Q); say('lists as published, desi prior: Dovekie %+.2f Pantheon+ %+.2f'%(score(d1,d0,s),score(d1,d0,q)))
# ---- selection corrections
z=np.load(HERE+'/data/meta_match.npz'); bc=z['bc']; ma=z['ma']
for f1,f2 in((0,1),(1,0),(0,0),(.5,.5)):
    a=mk(dict(D,mu=D['mu']+(1-f1)*bc),nd); e=dict(Q,mu=Q['mu']+(1-f2)*Q['bc']); say('selection corrections x %.1f in DES, x %.1f in Pantheon+: codes %+.2f telescopes %+.2f'%(f1,f2,score(p1,p0,Sum(a,mk(e,nq,g))),score(p1,p0,Sum(a,mk(e,nq,T)))))
# ---- contours in w0, wa
pf=Post('spa',1,dw=.01,da=.04,nq=2); w0=np.round(pf.P[:,3],4); wa=np.round(pf.P[:,4],4); a0=np.unique(w0); aa=np.unique(wa); i=np.searchsorted(a0,w0); j=np.searchsorted(aa,wa)
def dens(l): lw=pf.lw+l; w=np.exp(lw-lse(lw)); h=np.zeros((len(a0),len(aa))); np.add.at(h,(i,j),w); return h
C={'desi_cmb':dens(0),'with_sn_codes':dens(A.lnL(pf.x)),'with_sn_telescopes':dens(AT.lnL(pf.x)),'with_dovekie_as_published':dens(mk(D).lnL(pf.x)),'with_pantheonplus_as_published':dens(mk(Q).lnL(pf.x))}
np.savez_compressed(HERE+'/data/contours.npz',w0=a0,wa=aa,**C)
for k,h in C.items(): m0=(h.sum(1)*a0).sum(); ma_=(h.sum(0)*aa).sum(); say('CONTOUR %-32s mean w0 %.3f wa %.2f sd %.3f %.2f'%(k,m0,ma_,np.sqrt((h.sum(1)*(a0-m0)**2).sum()),np.sqrt((h.sum(0)*(aa-ma_)**2).sum())))
# ---- fixed points
from scipy.optimize import least_squares
def best2(c,w0,wa):
    m,C=CMB[c]; Li=np.linalg.inv(np.linalg.cholesky(C)); f=lambda p:(lambda P:(lambda o:np.r_[bao(P,o[0],o[1])[0],Li@(np.array([o[2][0],P[0,0],P[0,1]])-m)])(dist(P)))(np.array([[p[0]*.0224,p[1]*.141,p[2]*68,w0,wa]])); q=least_squares(f,[1,1,1.],x_scale=[.01,.02,.02],xtol=1e-12); return 2*q.cost,np.array([[q.x[0]*.0224,q.x[1]*.141,q.x[2]*68,w0,wa]])
PT={'constant':(-1,0),'centre':(-.552,-1.266),'weak':(-.90,-.34)}; X={k:shape(dist(best2('spa',*v)[1])[0]) for k,v in PT.items()}
for k in PT: say('POINT %-9s supernova chi2 codes %.2f telescopes %.2f'%(k,-2*A.lnL(X[k])[0],-2*AT.lnL(X[k])[0]))
# ---- binned residuals, each survey with its own zero point
rows=[]; curves=[]; zz=np.linspace(.01,1.2,120); WZ=interp(zz)
for nm,d,sel,nb in(('DES',D,nd,9),('Pan-STARRS',Q,np.isin(g,[15,150]),7),('SDSS',Q,g==1,6),('SNLS',Q,g==4,5)):
    s=mk(d,sel); I=sl.cho_solve((s.L,True),np.eye(s.n)); one=np.ones(s.n); zs=d['z'][sel]; r=lambda x:s.y-s.W@x[0]; off=lambda x:(one@I@r(x))/(one@I@one); y=r(X['constant'])-off(X['constant'])
    if nm=='Pan-STARRS': ed=np.r_[0,.02,.04,.1,np.quantile(zs[zs>.1],[.25,.5,.75,1])]
    else: ed=np.quantile(zs,np.linspace(0,1,nb+1))
    G_=np.stack([(zs>=l)&((zs<h) if h<ed[-1] else (zs<=h)) for l,h in zip(ed[:-1],ed[1:])],1).astype(float); V=np.linalg.inv(G_.T@I@G_); u=V@(G_.T@I@y); er=np.sqrt(np.diag(V)-1/(one@I@one)); zc=(G_*zs[:,None]).sum(0)/G_.sum(0); assert G_.sum()==s.n
    for k in range(len(u)): rows.append([nm,'%.4f'%zc[k],int(G_[:,k].sum()),'%.2f'%(1e3*u[k]),'%.2f'%(1e3*er[k])])
    for k in('centre','weak'): c=1e3*(WZ@(X[k]-X['constant'])[0]+off(X[k])-off(X['constant'])); m=(zz>=zs.min()*.9)&(zz<=zs.max()*1.05); curves+=[[nm,k,'%.3f'%a,'%.2f'%b] for a,b in zip(zz[m],c[m])]
    say('RESID',nm,'n',s.n,'chi2 against constant: centre %+.2f weak %+.2f'%tuple(-2*(s.lnL(X[k])-s.lnL(X['constant']))[0] for k in('centre','weak')))
write('binned_residuals.csv',['survey','redshift','light_curves','residual_mmag','error_mmag'],rows); write('binned_residual_curves.csv',['survey','model','redshift','curve_mmag'],curves)
# ---- compressed likelihood on 33 nodes of ln(1+z)
write('compressed_likelihood_codes.csv',['node','ln1pz','reference_distance_Mpc','b']+['F%d'%k for k in range(K+1)],[[k,repr(float(UN[k])),repr(float(np.r_[0,REF[1:]][k])),repr(float(A.b[k]))]+[repr(float(v)) for v in A.F[k]] for k in range(K+1)]); say('compressed constant term c = %r'%float(A.c))
# ---- list of light curves
M=[l.split() for l in open(G+'dov/DES-Dovekie_Metadata.csv') if l.startswith('SN:')]; h=next(l for l in open(G+'dov/DES-Dovekie_Metadata.csv') if l.startswith('VARNAMES')).split()[1:]; col=lambda n:np.array([M[j][h.index(n)+1] for j in ma])
pos=lambda ra,de:(lambda r,d:np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],1))(np.radians(ra),np.radians(de))
i1=np.where(nq)[0]; i2=np.where(nd)[0]; xq=pos(Q['ra'][i1],Q['dec'][i1]); xd=pos(col('HOST_RA')[i2].astype(float),col('HOST_DEC')[i2].astype(float)); tq=Q['mjd'][i1]; td=col('PKMJD')[i2].astype(float); par=list(range(len(i1)+len(i2)))
def root(a):
    while par[a]!=a: a=par[a]
    return a
sep=lambda a,b:np.degrees(np.arccos(np.clip(a@b.T,-1,1)))*3600
u,v=np.where(np.triu(sep(xq,xq)<4,1)&(abs(tq[:,None]-tq)<20)); [par.__setitem__(root(int(b)),root(int(a))) for a,b in zip(u,v)]; n_in=len(u)
u,v=np.where((sep(xq,xd)<15)&(abs(tq[:,None]-td)<20)); [par.__setitem__(root(len(i1)+int(b)),root(int(a))) for a,b in zip(u,v)]
rt=[root(a) for a in range(len(par))]; num={}; ev=[num.setdefault(r,len(num)+1) for r in rt]; say('light curves',len(par),'distinct supernovae',len(num),'pairs inside Pantheon+',n_in,'pairs DES with Pantheon+',len(u)); cid=col('CID')
TN={15:'Pan-STARRS',61:'CfA',51:'KAIT',100:'Hubble'}
rows=[['Pantheon+',Q['id'][a],int(g[a]),NAME[int(g[a])],TN.get(int(T[a]),NAME[int(g[a])]),'%.5f'%Q['z'][a],ev[k]] for k,a in enumerate(i1)]+[['DES-Dovekie',cid[a],10,'DES','DES','%.5f'%D['z'][a],ev[len(i1)+k]] for k,a in enumerate(i2)]; write('light_curves.csv',['list','name','survey_code','survey','telescope_group','zHD','supernova'],rows)
sv=[]
for k in sorted(set(r[2] for r in rows)): r=[x for x in rows if x[2]==k]; zz_=[float(x[5]) for x in r]; sv.append([k,NAME[k],r[0][4],len(r),'%.3f'%min(zz_),'%.3f'%np.median(zz_),'%.3f'%max(zz_)])
write('surveys.csv',['survey_code','survey','telescope_group','light_curves','z_min','z_median','z_max'],sv)
# ---- mocks for the weak change
for nm,sn in(('20 codes',A),('real telescopes',AT)):
    ob=score(p1,p0,sn); m=mocks(p1,p0,sn,np.repeat(X['weak'],3000,0),77); say('MOCK %-16s obs %+.2f | changing, weak -0.90 -0.34 median %+.2f P(S<=obs) %.4f P(S<=-2.3) %.3f P(S<0) %.3f P(S>=2.3) %.3f'%(nm,ob,np.median(m),(m<=ob).mean(),(m<=-2.3).mean(),(m<0).mean(),(m>=2.3).mean()))
say('RESULT r7 done %.0f s'%(time.time()-t0))
