"""own systemic proper motion of a dwarf from one Gaia field: mixture of satellite and field in position, colour-magnitude and proper motion.
Template of the old metal-poor sequence = the stars of the globular cluster M92 themselves (same release), moved to the distance and reddening."""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/own_motions.py
import json
import numpy as np
from scipy.ndimage import gaussian_filter
from satplane_model import S,basis,VSUN,K,R0,ZSUN
FD=os.environ.get('SATPLANE_FIELDS','data/fields'); OUT=os.environ.get('SATPLANE_OWN','data/pm_own.jsonl')   # fields: files of own_fields.py
meta=json.load(open(FD+'/meta.json'));SK={d['key']:d for d in S}
A0={k:m['a0'] for k,m in meta.items() if m.get('a0') is not None}
GB=np.arange(12,21.26,0.1); CB=np.arange(-0.7,2.01,0.05)
def load(k,rel):
    z=np.load(f'{FD}/{k}_{rel}.npz'); A=z['A']; m=np.isfinite(A).all(1); return A[m],float(z['G'])
def tangent(ra,dec,ra0,de0):
    a,d,a0,d0=map(np.radians,(ra,dec,ra0,de0)); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    return np.degrees(np.cos(d)*np.sin(a-a0)/c)*60,np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)*60
def m92(rel):
    A,_=load('ngc_6341',rel); x,y=tangent(A[:,0],A[:,1],259.2808,43.1359); r=np.hypot(x,y)
    ch=(A[:,4]+4.935)**2/(A[:,6]**2+.05**2)+(A[:,5]+0.625)**2/(A[:,7]**2+.05**2)
    s=(r>1.5)&(r<12)&(ch<6)&(A[:,8]<=1); return A[s,9]-14.595-0.05,A[s,10]-0.025   # (m-M)0 14.595 (8.29 kpc), E(B-V) 0.02
def cmdsat(rel,mu0,a0):
    M,c=m92(rel); M=M+mu0+0.84*a0; c=c+0.43*a0; H=np.zeros((len(GB)-1,len(CB)-1))
    # weight against the faint cut of M92 itself is not needed for relative membership; HB+RGB+MSTO kept. smear: 0.1 mag in G, colour 0.05 rising to 0.16 at G=20.8
    for j in range(5):
        dm=(j-2)*0.08
        h,_,_=np.histogram2d(M+dm,c,bins=(GB,CB)); H+=h
    g=0.5*(GB[1:]+GB[:-1]); out=np.zeros_like(H)
    for i in range(len(g)):
        s=np.hypot(0.045,0.05*10**(0.35*(g[i]-19.5)))/0.05; out[i]=gaussian_filter(H[i],s,mode='constant')
    out=gaussian_filter(out,(1,0),mode='constant')+1e-6*H.sum()/H.size; return out
def look(H,G,c): return H[np.clip(np.digitize(G,GB)-1,0,H.shape[0]-1),np.clip(np.digitize(c,CB)-1,0,H.shape[1]-1)]
def g2(d,Cx,Cy,Cc): det=Cx*Cy-Cc**2; q=(d[...,0]**2*Cy-2*d[...,0]*d[...,1]*Cc+d[...,1]**2*Cx)/det; return np.exp(-q/2)/(2*np.pi*np.sqrt(det))
def xd(P,Cx,Cy,Cc,K0=4,it=60,seed=1):
    """field motions: sum of Gaussians convolved with each star's error (extreme deconvolution)"""
    rng=np.random.default_rng(seed); mu=P[rng.choice(len(P),K0)].copy(); V=np.array([np.eye(2)*s for s in np.geomspace(.3,9,K0)]); w=np.ones(K0)/K0
    for _ in range(it):
        T=[(V[j][0,0]+Cx,V[j][1,1]+Cy,V[j][0,1]+Cc) for j in range(K0)]; p=np.array([w[j]*g2(P-mu[j],*T[j]) for j in range(K0)]); q=p/(p.sum(0)+1e-300); w=q.sum(1)/q.sum()
        for j in range(K0):
            a,b,c=T[j]; det=a*b-c*c; d=P-mu[j]; ix=(b*d[:,0]-c*d[:,1])/det; iy=(a*d[:,1]-c*d[:,0])/det
            bx=mu[j,0]+V[j][0,0]*ix+V[j][0,1]*iy; by=mu[j,1]+V[j][0,1]*ix+V[j][1,1]*iy; n=q[j].sum()+1e-9
            Bxx=V[j][0,0]-(V[j][0,0]**2*b-2*V[j][0,0]*V[j][0,1]*c+V[j][0,1]**2*a)/det; Byy=V[j][1,1]-(V[j][0,1]**2*b-2*V[j][0,1]*V[j][1,1]*c+V[j][1,1]**2*a)/det
            Bxy=V[j][0,1]-(V[j][0,0]*(b*V[j][0,1]-c*V[j][1,1])+V[j][0,1]*(-c*V[j][0,1]+a*V[j][1,1]))/det
            m=np.array([(q[j]*bx).sum(),(q[j]*by).sum()])/n; X,Y=bx-m[0],by-m[1]
            V[j]=np.array([[(q[j]*(X*X+Bxx)).sum(),(q[j]*(X*Y+Bxy)).sum()],[(q[j]*(X*Y+Bxy)).sum(),(q[j]*(Y*Y+Byy)).sum()]])/n+np.eye(2)*1e-3; mu[j]=m
    return w,mu,V
def measure(k,rel,infl=1.057,full=False):
    d=SK[k]; m=meta[k]; A,Gl=load(k,rel); x,y=tangent(A[:,0],A[:,1],m['ra'],m['dec']); r=np.hypot(x,y); R=m['R']*60
    if rel=='gaiadr4': s=(A[:,11]<3)&(A[:,12]>=8)
    else: s=(A[:,12]>=8)
    A,x,y,r=A[s],x[s],y[s],r[s]; rh=d['rh']; e=d['ell'] if d['ell']==d['ell'] else 0.; pa=np.radians(d['pa'] if d['pa']==d['pa'] else 0.)
    u=x*np.sin(pa)+y*np.cos(pa); v=x*np.cos(pa)-y*np.sin(pa); re=np.hypot(u,v/(1-e)); 
    ex=re/(rh/1.678); fr=np.exp(-ex)/(2*np.pi*(rh/1.678)**2*(1-e))   # exponential
    gx=np.linspace(-R,R,241); gg=np.meshgrid(gx,gx); ins=np.hypot(*gg)<R; uu=gg[0]*np.sin(pa)+gg[1]*np.cos(pa); vv=gg[0]*np.cos(pa)-gg[1]*np.sin(pa)
    if rh>gx[1]-gx[0]: fr=fr/((np.exp(-np.hypot(uu,vv/(1-e))/(rh/1.678))/(2*np.pi*(rh/1.678)**2*(1-e)))[ins].sum()*(gx[1]-gx[0])**2)
    pbg=1/(np.pi*R**2)
    dsp=(9 if d['MV']<-7 else 4)/(K*d['D'])
    Cx,Cy=(infl*A[:,6])**2,(infl*A[:,7])**2; Cc=infl**2*A[:,8]*A[:,6]*A[:,7]; P=A[:,4:6]
    out=re>(4*rh if 4*rh<0.7*R else 2.5*rh if 2.5*rh<0.8*R else 0.8*R/1.0*0+1.5*rh)
    if out.sum()<300: out=re>np.percentile(re,60)
    H,_,_=np.histogram2d(A[out,9],A[out,10],bins=(GB,CB)); H=gaussian_filter(H,(2.0,1.2))+1e-3*out.sum()/H.size; H/=H.sum()
    a0=A0.get(k,0.1); T=cmdsat(rel,d['mu0'],a0); lim=GB[:-1]<Gl; T[~lim]=0; T/=T.sum()
    idx=np.where(out)[0]; idx=idx if len(idx)<15000 else np.random.default_rng(3).choice(idx,15000,replace=False)
    w,mu,V=xd(P[idx],Cx[idx],Cy[idx],Cc[idx])
    pb=sum(w[j]*g2(P-mu[j],V[j][0,0]+Cx,V[j][1,1]+Cy,V[j][0,1]+Cc) for j in range(len(w)))
    B=pbg*look(H,A[:,9],A[:,10])*pb; Q=fr*look(T,A[:,9],A[:,10]); keep=Q*g2(np.zeros((1,2)),Cx,Cy,Cc)>1e-4*B
    B,Q,P,Cx,Cy,Cc=B[keep],Q[keep],P[keep],Cx[keep]+dsp**2,Cy[keep]+dsp**2,Cc[keep]; N=len(A)
    # blind start: grid of motions within 600 km/s across the line of sight in the Galactic rest frame
    ra_,e_,n_=basis(m['ra'],m['dec']); D=d['D']; ref=-np.array([VSUN@e_,VSUN@n_])/(K*D); vm=min(6.0,600/(K*D)); FS=np.geomspace(3,max(30,0.8*N),14)/N
    def lnL(mus):
        S_=np.array([Q*g2(P-u,Cx,Cy,Cc) for u in mus]); return np.array([np.log((1-f)*B+f*S_).sum(1)+(N-len(B))*np.log(1-f) for f in FS]).T  # (n,FS)
    ng=61 if vm>2 else 41; ax=np.linspace(-vm,vm,ng); g=np.array([(a,b) for a in ax for b in ax if a*a+b*b<=vm*vm])+ref
    LL=np.concatenate([lnL(g[i:i+100]) for i in range(0,len(g),100)]); b=g[LL.max(1).argmax()]; L0=(N*np.log(1)+np.log(B).sum()); h=ax[1]-ax[0]
    # second mode, at least 4 steps away
    far=np.hypot(*(g-b).T)>6*h; dsec=float(LL.max()-LL[far].max()) if far.any() else 99.
    for it in range(12):
        q=np.linspace(-1,1,15); gg_=np.array([(i,j) for i in q for j in q])*4*h+b; l=lnL(gg_); mx=l.max(1); b=gg_[mx.argmax()]
        p=np.exp(l-l.max()).sum(1); p/=p.sum(); me=p@gg_; Cv=((gg_-me).T*p)@(gg_-me); sd=np.sqrt(np.diag(Cv)).max(); step=8*h/14
        if sd<1.0*step: h=max(h*0.4,1e-5); 
        elif sd>1.9*h: h*=1.4
        else: break
        b=me
    f=FS[l[mx.argmax()].argmax()]; s_=f*Q*g2(P-me,Cx,Cy,Cc); pm=s_/(s_+(1-f)*B)
    return dict(key=k,rel=rel,pmra=float(me[0]),pmdec=float(me[1]),e1=float(np.sqrt(Cv[0,0])),e2=float(np.sqrt(Cv[1,1])),rho=float(Cv[0,1]/np.sqrt(Cv[0,0]*Cv[1,1])),nmem=float(pm.sum()),n50=int((pm>.5).sum()),tsS=float(2*(LL.max()-L0)),dsec=dsec,N=N,G=Gl)
if __name__=='__main__':
    import time
    fo=OUT; done={(json.loads(l)['key'],json.loads(l)['rel']) for l in open(fo)} if os.path.exists(fo) else set()
    ks=sys.argv[1:] or [k for k in meta if k!='ngc_6341']
    for k in ks:
        for rel in('gaiadr3','gaiadr4'):
            if (k,rel) in done or not os.path.exists(f'{FD}/{k}_{rel}.npz'): continue
            t=time.time()
            try: r=measure(k,rel)
            except Exception as ex: print(k,rel,'FAIL',repr(ex)[:150]);continue
            open(fo,'a').write(json.dumps(r)+'\n'); d=SK[k]
            print('%-18s %s %.3f±%.3f %.3f±%.3f n%.0f TS%.0f sec%.1f | DR3 lit %.3f±%.3f %.3f±%.3f  %.1fs'%(k,rel[-3:],r['pmra'],r['e1'],r['pmdec'],r['e2'],r['nmem'],r['tsS'],r['dsec'],d['pmra'],d.get('epmra',0),d.get('pmdec',0) or 0,d.get('epmdec',0) or 0,time.time()-t),flush=True)
