"""third program: python code/b.py ; own clouds (forward throw), own coverage map, own grids"""
import json,re,sys,os,numpy as np,warnings,time; warnings.filterwarnings('ignore'); t0=time.time()
from astropy.time import Time; from astropy.coordinates import get_body_barycentric_posvel; from astropy.utils import iers; iers.conf.auto_download=False
exec(open('code/a.py').read().split('# --- barycentric')[1].split('rng=np.random')[0].split('\n',1)[1])   # h2b, sun, R only
D=np.radians; rng=np.random.default_rng(20261224); wr=lambda x: np.remainder(x,2*np.pi)
def earth(jd): p,v=get_body_barycentric_posvel('earth',Time(jd,format='jd',scale='tdb'),ephemeris='builtin'); return R@p.xyz.to_value('au')
# ---------- all finds: place and magnitude at discovery (middle of the half month of the designation)
def two(q,e,i,O,w,tp,jd): # heliocentric two-body position, good enough over years for a map
    a=q/(1-e); M=np.sqrt(mu/a**3)*(jd-tp); M=np.remainder(M+np.pi,2*np.pi)-np.pi; E=np.sign(M)*np.minimum(np.cbrt(6*np.abs(M)),np.pi)
    for _ in range(60): E=E-np.clip((E-e*np.sin(E)-M)/(1-e*np.cos(E)),-.4,.4)
    x=a*(np.cos(E)-e); y=a*np.sqrt(1-e*e)*np.sin(E); i,O,w=D(i),D(O),D(w)
    P=np.array([np.cos(O)*np.cos(w)-np.sin(O)*np.sin(w)*np.cos(i),np.sin(O)*np.cos(w)+np.cos(O)*np.sin(w)*np.cos(i),np.sin(w)*np.sin(i)]); Q=np.array([-np.cos(O)*np.sin(w)-np.sin(O)*np.cos(w)*np.cos(i),-np.sin(O)*np.sin(w)+np.cos(O)*np.cos(w)*np.cos(i),np.cos(w)*np.sin(i)]); return x*P+y*Q
if not os.path.exists('data/finds.npz'):
    d=json.load(open('data/all.json')); ix={k:n for n,k in enumerate(d['fields'])}; F=[]
    for r in d['data']:
        m=re.findall(r'\d{4} [A-Z]{2}\d*',r[ix['full_name']])
        if not m or r[ix['H']] is None: continue
        s=m[-1]; y=int(s[:4]); k='ABCDEFGHJKLMNOPQRSTUVWXY'.index(s[5]); jd=Time('%04d-%02d-%02d'%(y,k//2+1,8 if k%2==0 else 23)).jd
        X=two(*[float(r[ix[c]]) for c in ('q','e','i','om','w','tp')],jd); g=X+sun(jd)[0]-earth(jd); rr=np.linalg.norm(X); F.append((np.arctan2(X[1],X[0]),np.arcsin(X[2]/rr),rr,float(r[ix['H']])+5*np.log10(rr*np.linalg.norm(g)),jd,y*24+k,float(r[ix['data_arc']] or 0),float(r[ix['i']])))
    F=np.array(F); np.savez('data/finds.npz',F=F)
F=np.load('data/finds.npz')['F']; lam,bet,rr,V,jd,blk,arcd=F.T[:7]; inck=F.T[7]; J21=Time('2021-08-20').jd
# ---------- latitude law of ordinary bodies, for the correction finds -> search effort
gi=np.concatenate([np.abs(rng.normal(0,1,1)) for _ in range(1)]); N=400000
u=rng.random(N)<93*2.2**2/(93*2.2**2+7*17.**2); # Brown 2001: 93 and 7 are amplitudes, by number 18 percent are in the narrow part
x=np.linspace(.01,90,9000)
def dri(s,n): p=np.sin(D(x))*np.exp(-x**2/2/s**2); return np.interp(rng.random(n),np.cumsum(p)/p.sum(),x)
inc=np.where(u,dri(2.2,N),dri(17.,N)); bb=np.degrees(np.arcsin(np.sin(D(inc))*np.sin(rng.random(N)*2*np.pi))); h,_=np.histogram(np.abs(bb),np.arange(0,93,3)); dens=h/(np.sin(D(np.arange(3,93,3)))-np.sin(D(np.arange(0,90,3)))); dens=np.maximum(dens/dens[0],2e-3)
ih=inc[inc>10]; bh=np.degrees(np.arcsin(np.sin(D(ih))*np.sin(rng.random(len(ih))*2*np.pi))); hh,_=np.histogram(np.abs(bh),np.arange(0,93,3)); densh=hh/(np.sin(D(np.arange(3,93,3)))-np.sin(D(np.arange(0,90,3)))); densh=np.maximum(densh/densh[0],1e-2)
NL,NB=90,41 # cells 4 deg by 3 deg, latitude -61.5..61.5
cell=lambda l,b: (wr(l)/(2*np.pi)*NL).astype(int)%NL*NB+np.clip(((np.degrees(b)+61.5)/3).astype(int),0,NB-1)
def pb(e):
    p=[1.]
    for x in e: p=np.convolve(p,[1-x,x])
    return p
class Cov:
    def __init__(s,m,lat,w=None):
        law=densh if lat==2 else dens
        k=np.where(m)[0]; c=cell(lam[k],bet[k]); v=V[k]; ww=np.ones(len(k)) if w is None else w[k]
        if lat: ww=ww/np.interp(np.abs(np.degrees(bet[k])),np.arange(1.5,91,3),law)
        o=np.lexsort((-v,c)); s.c=c[o]*1000.-v[o]; s.W=np.concatenate([[0],np.cumsum(ww[o])])
    def __call__(s,c,m): # total weight of finds in the cell at least as faint as m
        a=np.searchsorted(s.c,c*1000.-60,side='left'); b=np.searchsorted(s.c,c*1000.-m,side='right'); return s.W[np.maximum(b,a)]-s.W[a]
# ---------- the bodies
B={}
for nm,a,q,i,vp,om,arc,p in json.load(open('data/members.json')): B[nm]=dict(a=a,q=q,e=1-q/a,i=D(i),vp=D(vp),om=D(om))
OLD='2000 CR105,2003 VB12,2004 VN112,2010 GB174,2012 VP113,2013 FT28,2013 RA109,2013 SY99,2013 UT15,2014 SR349,2015 RX245'.split(','); NEW='2016 SD106,2017 OF201,2018 VM35,2021 DK18,2021 RR205,2023 KQ14,2024 FX28,2025 LS2'.split(',')
d=json.load(open('data/all.json')); ix={k:n for n,k in enumerate(d['fields'])}
for r in d['data']:
    m=re.findall(r'\d{4} [A-Z]{2}\d*',r[ix['full_name']])
    if m and m[-1] in B:
        b=B[m[-1]]; b['H']=float(r[ix['H']]); s=m[-1]; k='ABCDEFGHJKLMNOPQRSTUVWXY'.index(s[5]); b['jd']=Time('%s-%02d-%02d'%(s[:4],k//2+1,8 if k%2==0 else 23)).jd
        X=h2b(*[float(r[ix[c]]) for c in ('q','e','i','om','w','tp')],float(r[ix['epoch']]))[6][0]; b['el']=[float(r[ix[c]]) for c in ('q','e','i','om','w','tp')]; Y=two(*b['el'],b['jd'])+sun(b['jd'])[0]; b['l']=np.arctan2(Y[1],Y[0]); b['b']=np.arcsin(Y[2]/np.linalg.norm(Y))
        # true anomaly in my barycentric orbit: angle from perihelion to the place, along the motion
        w=b['vp']-b['om']; uu=np.arctan2(np.sin(b['b'])/np.sin(b['i']),np.cos(b['l']-b['om'])*np.cos(b['b'])); b['u']=uu; b['f']=(uu-w+np.pi)%(2*np.pi)-np.pi; b['r']=np.linalg.norm(Y)
def options(b): # four orientations with the same place, distance, inclination: motion rising/falling, before/after perihelion
    s=np.arcsin(np.clip(np.sin(b['b'])/np.sin(b['i']),-1,1)); real=(np.cos(b['u'])>0,b['f']>0); out=[]
    for up in (real[0],not real[0]):
        for af in (real[1],not real[1]):
            u=s if up else np.pi-s; O=b['l']-np.arctan2(np.cos(b['i'])*np.sin(u),np.cos(u)); f=abs(b['f'])*(1 if af else -1); out.append((wr(O+u-f),wr(O)))
    return np.array(out)
def throw(b,n=300000):
    a,e,i=b['a'],b['e'],b['i']; nu=np.linspace(0,np.pi,4001); r=a*(1-e*e)/(1+e*np.cos(nu)); m=b['H']+5*np.log10(r*(r-1)); nmax=nu[np.searchsorted(m,27.,side='right')-1]; f=rng.uniform(-nmax,nmax,n); r=a*(1-e*e)/(1+e*np.cos(f)); O=rng.random(n)*2*np.pi; w=rng.random(n)*2*np.pi; u=w+f
    return dict(vp=wr(O+w),om=O,c=cell(O+np.arctan2(np.cos(i)*np.sin(u),np.cos(u)),np.arcsin(np.sin(i)*np.sin(u))),m=b['H']+5*np.log10(r*(r-1)),w0=r*r)
NBIN=72; BC=(np.arange(NBIN)+.5)*2*np.pi/NBIN; GM=D(np.arange(0,360,10.)); GK=np.arange(0,4.01,.5); TH=np.array([(m,k) for m in GM for k in GK]); S16=np.sin(D(16.)); E1=np.exp(TH[:,1:]*np.cos(BC-TH[:,:1]))
def hist(t,cov): w=t['w0']*cov(t['c'],t['m']); H=np.histogram2d(t['vp'],t['om'],bins=NBIN,range=[[0,2*np.pi]]*2,weights=w)[0]; return H/H.sum()
def L2(b,H): s=np.sin(b['i'])/S16; E2=np.exp(s*TH[:,1:]*np.cos(BC-TH[:,:1])); Z=E1@H@E2.T; return TH[:,1]*np.cos(b['vp']-TH[:,0])[:,None].T+0 if False else (TH[:,1]*np.cos(b['vp']-TH[:,0]))[:,None]+(s*TH[:,1]*np.cos(b['om']-TH[:,0]))[None,:]-np.log(Z)
def L1(b,only=None): 
    s=np.sin(b['i'])/S16; o=options(b); l=[(TH[:,1]*np.cos(v-TH[:,0]))[:,None]+(s*TH[:,1]*np.cos(O-TH[:,0]))[None,:] for v,O in o]; 
    if only=='two': l=l[:2]
    m=np.max(l,0); return l[0]-m-np.log(np.mean([np.exp(q-m) for q in l],0))
def lse(L): m=L.max(); return m+np.log(np.exp(L-m).sum())
def post(Ls): P=sum(Ls); ev=lse(P)-np.log(P.size); return P-lse(P),ev
def bf(P,Ls): return np.exp(lse(P+sum(Ls)))
if __name__=='__main__':
    print('finds',len(F),'since 2016',int((jd>Time('2016-01-01').jd).sum()),'check of options (deg):',max(np.degrees(np.abs(np.angle(np.exp(1j*(options(B[n])[0]-np.array([B[n]['vp'],B[n]['om']])))))).max() for n in OLD+NEW))
    T={n:throw(B[n]) for n in OLD+NEW+['2014 WB556']}; print('thrown %.0f s'%(time.time()-t0),flush=True)
    r30=rr>30; since=jd>Time('2016-01-01').jd; old=jd<J21; c80=(rr>30)&(rr<80)
    def covset(tag,b):
        near=np.abs(jd-b['jd'])<1.5*365.25
        return {'raw all finds (BB19 way)':(r30,0),'latitude-corrected, all':(r30,1),'lat-corr, 30-80 au, since 2016':(c80&since,1),'raw, 30-80 au, since 2016':(c80&since,0),'lat-corr, within 1.5 years':(c80&near,1),'lat-corr, beyond 50 au':(rr>50,1),'lat-corr, since 2021':(c80&(jd>Time('2021-01-01').jd),1),'lat-corr, 2+ oppositions':(c80&(arcd>200),1),'lat-corr, only bodies tilted > 10 deg':(r30&(inck>10),2),'lat-corr, tilted > 10, since 2016':(r30&since&(inck>10),2)}[tag]
    tags=['raw all finds (BB19 way)','latitude-corrected, all','lat-corr, 30-80 au, since 2016','raw, 30-80 au, since 2016','lat-corr, within 1.5 years','lat-corr, beyond 50 au','lat-corr, since 2021','lat-corr, 2+ oppositions','lat-corr, only bodies tilted > 10 deg','lat-corr, tilted > 10, since 2016']
    lo,hi=D(7.),D(118.6); inw=lambda t: ((BC>lo)&(BC<hi))
    C1={n:L1(B[n]) for n in OLD+NEW+['2014 WB556']}; C1t={n:L1(B[n],'two') for n in OLD+NEW+['2014 WB556']}
    P={}
    for lat in (0,1): P[lat]=post([L2(B[n],hist(T[n],Cov(r30&old,lat))) for n in OLD])
    P['c4']=post([C1[n] for n in OLD]); P['c2']=post([C1t[n] for n in OLD])
    for k,(p,ev) in P.items():
        a=np.exp(p).sum(1).reshape(36,9); c=np.exp(p).sum(0).reshape(36,9); i=np.unravel_index(a.argmax(),a.shape); j=np.unravel_index(c.argmax(),c.shape); print('H1 from the 11 old [%s]: evidence %.1f to 1; peak varpi %d k %.1f mean k %.2f; node %d kp %.1f mean %.2f'%(k,np.exp(ev),np.degrees(GM[i[0]]),GK[i[1]],(a.sum(0)*GK).sum(),np.degrees(GM[j[0]]),GK[j[1]],(c.sum(0)*GK).sum()))
    S7=[n for n in NEW if n!='2018 VM35']; S9=NEW+['2014 WB556']; noR=[n for n in NEW if n!='2021 RR205']; J=lambda x:1/x
    print('--- conditional statistic (place given). H1 from raw bias | H1 also conditional (free of sky maps throughout)')
    for lab,s in (('eight',NEW),('seven published after 20 Aug 2021',S7),('nine, every body not in the table',S9)): print('%-36s against, 4 options: %.0f to 1 | %.1f to 1 ; 2 options (perihelion only) %.1f | %.1f'%(lab,J(bf(P[0][0],[C1[n] for n in s])),J(bf(P['c4'][0],[C1[n] for n in s])),J(bf(P[0][0],[C1t[n] for n in s])),J(bf(P['c2'][0],[C1t[n] for n in s]))))
    print('leave one out, conditional throughout:',{n[2:]:round(float(J(bf(P['c4'][0],[C1[k] for k in NEW if k!=n]))),1) for n in NEW}); print('single factors for the cluster (H1 cond / H1 raw):',{n[2:]:(round(float(bf(P['c4'][0],[C1[n]])),2),round(float(bf(P[0][0],[C1[n]])),2)) for n in NEW})
    print('--- statistic with sky coverage'); K={}
    for tag in tags:
        L={}; ex=[]; e1=[]
        for n in S9:
            m,lat=covset(tag,B[n]); H=hist(T[n],Cov(m,lat)); L[n]=L2(B[n],H); g=H.sum(1); ex.append(g[inw(0)].sum()); q1=g*np.exp(1.8*np.cos(BC-D(62.))); e1.append(q1[inw(0)].sum()/q1.sum())
        p=P[1 if 'lat-corr' in tag or 'latitude' in tag else 0][0]; K[tag]=L; pz=p.reshape(len(TH),len(TH)); 
        # perihelion alone and pole alone: collapse the prior onto k'=0 rows
        i0=[i for i,(m,k) in enumerate(TH) if k==0][0]; pv=np.log(np.exp(pz).sum(1)); pp=np.log(np.exp(pz).sum(0)); bv=np.exp(lse(pv+sum(L[n][:,i0] for n in NEW))); bp=np.exp(lse(pp+sum(L[n][i0,:] for n in NEW)))
        pnull=[1.]; 
        for e in ex[:8]: pnull=np.convolve(pnull,[1-e,e])
        print('%-33s eight %.0f to 1, seven %.0f, nine %.0f | perihelion %.0f pole %.1f | in window by discovery alone %.2f of 8 (1 or fewer: %.2f), with the published cluster %.2f (1 or fewer: %.4f)'%(tag,J(bf(p,[L[n] for n in NEW])),J(bf(p,[L[n] for n in S7])),J(bf(p,[L[n] for n in S9])),J(bv),J(bp),sum(ex[:8]),pnull[:2].sum(),sum(e1[:8]),pb(e1[:8])[:2].sum()),flush=True)
    for tag in tags[:3]:
        L=K[tag]; p=P[0 if 'raw' in tag else 1][0]; print(tag,'| leave one out:',{n[2:]:round(float(J(bf(p,[L[k] for k in NEW if k!=n])))) for n in NEW},'| singles:',{n[2:]:round(float(bf(p,[L[n]])),2) for n in NEW}); A=sum(L[n] for n in NEW)
        ev=[lse(sum(L2(B[n],hist(T[n],Cov(r30&old,0 if 'raw' in tag else 1))) for n in OLD)+A)-2*np.log(len(TH))]; print('   all 19 together, for a cluster of free direction: %.2f to 1'%np.exp(ev[0]))
    print('all 19, conditional: %.2f to 1 (11 old %.1f)'%(np.exp(lse(sum(C1[n] for n in OLD+NEW))-2*np.log(len(TH))),np.exp(P['c4'][1])))
    # bootstrap of the surveys: half-month blocks drawn again
    ub=np.unique(blk[c80&since]); out=[]
    for z in range(60):
        cnt=dict(zip(ub,np.bincount(rng.integers(0,len(ub),len(ub)),minlength=len(ub)))); w=np.array([cnt.get(x,0) for x in blk],float); Ls=[L2(B[n],hist(T[n],Cov(c80&since&(w>0),1,w))) for n in NEW]; out.append(J(bf(P[1][0],Ls)))
    print('survey bootstrap (lat-corr, 30-80 au, since 2016): 5, 50, 95 percent:',np.round(np.percentile(out,[5,50,95]),0)); np.savez('data/b_state.npz',P0=P[0][0],P1=P[1][0],c4=P['c4'][0],c2=P['c2'][0]); print('sec %.0f'%(time.time()-t0))
