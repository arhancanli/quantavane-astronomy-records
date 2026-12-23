import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refl import *; import time; t0=time.time(); say=lambda *a:print(*a,flush=True)
D=load('dov'); Q=load('pp'); nd=D['g']==10; nq=Q['g']!=10
p1=Post('spa',1); p0=Post('spa',0); d1=Post('desi',1); d0=Post('desi',0); S2=lambda s:'spa %+.2f desi %+.2f'%(score(p1,p0,s),score(d1,d0,s))
DES=mk(D,nd); A=Sum(DES,mk(Q,nq,Q['g'])); base=score(p1,p0,A)
# ---- metadata of DES: fields and seasons
L=[l.split() for l in open(G+'dov/DES-Dovekie_Metadata.csv') if l.startswith('SN:')]; h=next(l for l in open(G+'dov/DES-Dovekie_Metadata.csv') if l.startswith('VARNAMES')).split()[1:]; ix=lambda k:h.index(k)+1
M={k:np.array([r[ix(k)] for r in L]) for k in('CID','IDSURVEY','FIELD','zHEL','MU','PKMJD','HOST_RA','HOST_DEC','biasCor_mu')}
key={}
for j in range(len(L)): key.setdefault((int(M['IDSURVEY'][j]),round(float(M['zHEL'][j]),5)),[]).append(j)
ma=np.full(len(D['z']),-1)
for i in range(len(ma)):
    c=[j for j in key.get((int(D['g'][i]),round(float(D['zh'][i]),5)),[]) if abs(float(M['MU'][j])-D['mu'][i])<.02]
    if c: ma[i]=min(c,key=lambda j:abs(float(M['MU'][j])-D['mu'][i]))
say('metadata rows',len(L),'matched',(ma>=0).sum(),'of',len(ma),'DES matched',((ma>=0)&nd).sum(),'distinct',len(set(ma[ma>=0])))
fld=np.array([M['FIELD'][j] if j>=0 else '?' for j in ma]); mjd=np.array([float(M['PKMJD'][j]) if j>=0 else 0 for j in ma]); bc=np.array([float(M['biasCor_mu'][j]) if j>=0 else np.nan for j in ma]); hra=np.array([float(M['HOST_RA'][j]) if j>=0 else -9 for j in ma]); hde=np.array([float(M['HOST_DEC'][j]) if j>=0 else -99 for j in ma])
season=np.array([int((m-56400)//365.25) if m>0 else -1 for m in mjd]); say('seasons',{int(s):int(((season==s)&nd).sum()) for s in sorted(set(season[nd]))},'fields',{f:int(((fld==f)&nd).sum()) for f in sorted(set(fld[nd]))})
# ---- 3 groupings
g=Q['g']; T=g.copy()
def lab(m): T=g.copy(); [np.place(T,np.isin(g,k),v) for v,k in m.items()]; return T
cfa=[61,62,63,64,65,66]; hst=[100,101,106]; low=[5,18,50,51,56,57,150]+cfa
schemes={'frozen split: 20 survey codes':g,'PS1 deep + Foundation joined (same telescope and camera)':lab({15:[15,150]}),'real telescopes (PS1 joined, CfA joined, KAIT joined, HST joined)':lab({15:[15,150],61:cfa,51:[51,57],100:hst}),'all z<0.1 programmes one group, SDSS SNLS PS1 HST own':lab({5:low,100:hst}),
 'near/far only in Pantheon+ (z<0.1 against rest)':(Q['z']<.1).astype(int),'Pantheon+ without DES one zero point':0*g}
say('n groups with fewer than 10:',[(int(k),int((g[nq]==k).sum())) for k in sorted(set(g[nq])) if (g[nq]==k).sum()<10])
for k,l in schemes.items(): q=mk(Q,nq,l); say('GROUP %-68s zp %2d  others alone %s | with DES %s'%(k,q.ng,S2(q),S2(Sum(DES,q))))
cut=[Q['z']]
SQ=mk(Q,nq,g)
for k,l in {'DES one':0*season,'DES by season':season,'DES by field letter':np.array([f[0] for f in fld]),'DES by field':fld,'DES by season and field letter':np.array(['%d%s'%(s,f[0]) for s,f in zip(season,fld)]),'DES z<0.5 / z>0.5 split':(D['z']>.5).astype(int)}.items():
    l=np.asarray(l); s=mk(D,nd,l); say('DESCUT %-34s zp %2d  DES alone %s | with others %s'%(k,s.ng,S2(s),S2(Sum(s,SQ))))
for s in sorted(set(season[nd])): 
    if ((season==s)&nd).sum()>50: say('DES season',s,((season==s)&nd).sum(),S2(mk(D,nd&(season==s))),'| all without it',S2(Sum(mk(D,nd&(season!=s)),SQ)))
for a,b in((0,.3),(0,.5),(0,.7),(0,.85),(.2,2),(.3,2),(.5,2)): k=nd&(D['z']>a)&(D['z']<b); say('DES z %.2f-%.2f n %d %s'%(a,b,k.sum(),S2(mk(D,k))))
for nm,k in(('SDSS',g==1),('SNLS',g==4),('PS1 deep',g==15),('Foundation',g==150),('PS1+Foundation',np.isin(g,[15,150])),('z<0.1 programmes own zp',np.isin(g,low)&nq),('HST',np.isin(g,hst))):
    say('ONE %-24s n %4d alone %s | all without it %+.2f'%(nm,(k&nq).sum(),S2(mk(Q,k&nq,g if 'own' in nm or nm=='HST' else None)),score(p1,p0,Sum(DES,mk(Q,nq&~k,g)))))
say('all without DES %s'%S2(SQ)); 
# usual lists: where the preference sits
for nm,d in(('Dovekie',D),('Pantheon+',Q)):
    near=(d['z']<.1)&(d['g']!=10) if nm=='Dovekie' else (d['z']<.1); nf=near.astype(int)
    for k,l in(('one zero point',0*nf),('near/far step free',nf),('survey codes free',d['g'])):
        s=mk(d,None,l); a=best('spa',s,0); b=best('spa',s,1); say('USUAL %-10s %-20s zp %2d S %+.2f  dchi2 with DESI+CMB %.2f = %.2f sigma'%(nm,k,s.ng,score(p1,p0,s),a[0]-b[0],sig(a[0]-b[0])))
# ---- 4 double use
from collections import Counter
c=Counter(Q['id'][nq]); say('Pantheon+ part: light curves',nq.sum(),'names',len(c),'seen twice or more',sum(v>1 for v in c.values()))
def pos(ra,de): r,d=np.radians(ra),np.radians(de); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],1)
X=pos(Q['ra'],Q['dec']); Y=pos(hra,hde); i1,i2=np.where(nq)[0],np.where(nd&(ma>=0))[0]; sep=np.degrees(np.arccos(np.clip(X[i1]@Y[i2].T,-1,1)))*3600; a,b=np.where(sep<15); 
hit=[(i1[u],i2[v]) for u,v in zip(a,b) if abs(Q['mjd'][i1[u]]-mjd[i2[v]])<20]; say('DES(Dovekie) x Pantheon+ others within 15 arcsec of the host:',len(a),'and within 20 days:',len(hit),[(str(Q['id'][u]),int(g[u]),str(M['CID'][ma[v]]),round(float(Q['z'][u]),4),round(float(D['z'][v]),4),round(float(Q['mjd'][u]-mjd[v]),1)) for u,v in hit][:12])
# internal: same event at the same place under other names
s=np.degrees(np.arccos(np.clip(X[i1]@X[i1].T,-1,1)))*3600; u,v=np.where(np.triu(s<4,1)); pr=[(i1[x],i1[y]) for x,y in zip(u,v) if abs(Q['mjd'][i1[x]]-Q['mjd'][i1[y]])<20]; rho=[Q['C'][x,y]/np.sqrt(Q['C'][x,x]*Q['C'][y,y]) for x,y in pr]
say('Pantheon+ internal pairs of the same event',len(pr),'correlation in the matrix: median %.2f min %.2f; typical other pair %.3f'%(np.median(rho),np.min(rho),np.median(Q['C'][np.ix_(i1[:400],i1[:400])][np.triu_indices(400,1)]/.02)))
drop=set(); [drop.add(y) for x,y in pr if x not in drop]; kk=nq.copy(); kk[list(drop)]=False; kd=nd.copy(); kd[[v for u,v in hit]]=False
say('distinct supernovae in the primary set',kk.sum()+kd.sum(),'S with each supernova once: %s'%S2(Sum(mk(D,kd),mk(Q,kk,g))))
# cross covariance taken from Pantheon+ itself: its own DES supernovae (203) with the other surveys, smoothed in redshift
pd=np.where(~nq)[0]; zo=Q['z'][pd]; zi=D['z'][nd]; w=np.exp(-.5*((zi[:,None]-zo[None])/.05)**2); w/=w.sum(1,keepdims=True); X12=w@Q['C'][np.ix_(pd,np.where(nq)[0])]
for f in(0,.5,1.):
    n1,n2=nd.sum(),nq.sum(); C=np.zeros((n1+n2,)*2); C[:n1,:n1]=D['C'][np.ix_(nd,nd)]; C[n1:,n1:]=Q['C'][np.ix_(nq,nq)]; C[:n1,n1:]=f*X12; C[n1:,:n1]=f*X12.T
    try: s=SN(np.r_[D['z'][nd],Q['z'][nq]],np.r_[D['zh'][nd],Q['zh'][nq]],np.r_[D['mu'][nd],Q['mu'][nq]],C,onehot(np.r_[10*np.ones(n1,int),g[nq]])); say('cross covariance x %.1f: S %s'%(f,S2(s)))
    except Exception as e: say('cross covariance x',f,'fails',type(e).__name__)
say('typical cross covariance element (mag^2) %.2e, DES own typical off-diagonal %.2e'%(np.median(np.abs(X12)),np.median(np.abs(D['C'][np.ix_(nd,nd)][:300,300:600]))))
# selection correction inside DES
b=np.nan_to_num(bc,nan=np.nanmedian(bc[nd])); z=D['z']; say('DES correction by z',[(a,round(float(np.nanmean(bc[nd&(abs(z-a)<.05)])),3)) for a in(.2,.4,.6,.8,1.)])
for f in(0,.1,.2,.4): say('DES selection correction uncertain by %.0f percent (one common factor): S %s'%(100*f,S2(Sum(mk(D,nd,None,f*f*np.outer(b,b)),SQ))))
for f in(.02,.05,.1): u=np.log1p(z); say('free drift in DES of %.2f mag per ln(1+z), Gaussian: S %s'%(f,S2(Sum(mk(D,nd,None,f*f*np.outer(u,u)),SQ))))
x0=p0.x[np.argmax(p0.w)]; k=np.argmax(p1.w); dm=interp([.1,.2,.4,.6,.8,1.])@(p1.x[k]-x0); say('changing (DESI+CMB best) minus constant, mag at z .1 .2 .4 .6 .8 1., zero at .2:',np.round(dm-dm[1],3))
np.savez(HERE+'/data/meta_match.npz',ma=ma,season=season,bc=bc); say('RESULT r2 done %.0f s'%(time.time()-t0))
