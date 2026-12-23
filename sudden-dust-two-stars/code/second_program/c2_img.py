"""check2: place of the new light from unWISE yearly pictures (cumulative coadds taken apart). Works on P numbers only. Output verdict_img.csv, data for plots."""
import json,tarfile,io,gzip,glob,os,sys,numpy as np,warnings,hashlib,time; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares,nnls
S='scratch/c2b/'; H='collisions/check2/'; N=json.load(open(S+'neigh.json')); Vs=['allwise','neo1','neo2','neo3','neo4','neo5','neo6','neo7','neo11']; YR=dict(neo1=2014.5,neo2=2015.5,neo3=2016.5,neo4=2017.5,neo5=2018.5,neo6=2019.5,neo7=2020.5,neo11=2022.9)
def load(p,b):
    O={}
    for v in Vs:
        f=S+f'im/{p}_{v}.tgz'
        if not os.path.exists(f): return None
        t=tarfile.open(f); best=None; I={}
        for m in t.getmembers():
            if f'-w{b}-' not in m.name: continue
            d=t.extractfile(m).read(); d=gzip.decompress(d) if m.name.endswith('gz') else d; h=fits.open(io.BytesIO(d))[0]; k=m.name.split('-w')[0].split('/')[-1]; I.setdefault(k,{})['n' if '-n-m' in m.name else 'i']=h
        for k,x in I.items():
            if 'i' in x and 'n' in x: O.setdefault(k,{})[v]=x
    O={k:x for k,x in O.items() if len(x)==len(Vs)}
    if not O: return None
    k=max(O,key=lambda k:min(O[k]['neo7']['i'].data.shape)*1e6+np.median(O[k]['neo7']['n'].data)); return O[k]
def psf(q,dx,dy): r2=dx**2+dy**2; s1,s2,w=q; return (1-w)*np.exp(-r2/2/s1**2)/(2*np.pi*s1**2)+w*np.exp(-r2/2/s2**2)/(2*np.pi*s2**2)
def stars(I,sig):
    P=[]; n=I.shape[0]
    for y in range(8,I.shape[0]-8):
        for x in range(8,I.shape[1]-8):
            v=I[y,x]
            if v<60*sig or v<I[y-3:y+4,x-3:x+4].max(): continue
            P.append((v,x,y))
    P.sort(reverse=True); return [p for p in P if not any(o is not p and np.hypot(o[1]-p[1],o[2]-p[2])<7 and o[0]>.05*p[0] for o in P)][:12]
def cut(I,x,y,r=5): x,y=int(round(x)),int(round(y)); yy,xx=np.mgrid[y-r:y+r+1,x-r:x+r+1]; return I[y-r:y+r+1,x-r:x+r+1],xx,yy
def fitpsf(I,sig):
    st=stars(I,sig)[:10]
    if not st: return (1.05,2.2,.15),[]
    C=[cut(I,x,y) for _,x,y in st]
    def res(p,full=False):
        q=(p[0],p[1],p[2]); r=[]
        for i,(c,xx,yy) in enumerate(C):
            m=psf(q,xx-p[3+2*i],yy-p[4+2*i]).ravel(); A=np.c_[m,np.ones(m.size)]; k,*_=np.linalg.lstsq(A,c.ravel(),rcond=None); r.append((c.ravel()-A@k)/max(k[0],1)*30)
        return np.concatenate(r)
    s=least_squares(res,[1.05,2.2,.15]+[z for _,x,y in st for z in (x,y)],bounds=([.7,1.3,0]+[-np.inf]*(2*len(st)),[1.6,4,.6]+[np.inf]*(2*len(st))),loss='soft_l1',f_scale=.02); return tuple(s.x[:3]),[(st[i][0],s.x[3+2*i],s.x[4+2*i]) for i in range(len(st))]
def fit1(D,q,x0,y0,r=4,sig=1.):
    best=None
    for sx in (-1,0,1):
        for sy in (-1,0,1):
            c,xx,yy=cut(D,x0,y0,r)
            def res(p): m=psf(q,xx-p[0],yy-p[1]).ravel(); A=np.c_[m,np.ones(m.size)]; k,*_=np.linalg.lstsq(A,c.ravel(),rcond=None); return (c.ravel()-A@k)/sig
            s=least_squares(res,[x0+sx,y0+sy],bounds=([x0-3.2,y0-3.2],[x0+3.2,y0+3.2]))
            if best is None or s.cost<best.cost: best=s
    p=best.x; m=psf(q,xx-p[0],yy-p[1]).ravel(); A=np.c_[m,np.ones(m.size)]; k,*_=np.linalg.lstsq(A,c.ravel(),rcond=None); chi=2*best.cost/(c.size-4); cov=np.linalg.pinv(best.jac.T@best.jac)*max(chi,1); return p,k[0],np.sqrt(np.diag(cov)),chi
def scene(I,q,X,Y,r=6,prior=None):
    """tie the frame: all Gaia sources at fixed places, fluxes not below zero, one common shift (prior from the isolated stars of the whole list)"""
    c,xx,yy=cut(I,X[0],Y[0],r); w=1/np.hypot(.02*np.maximum(c,0),np.median(abs(c-np.median(c)))*.05+1).ravel(); lo=np.percentile(c,5)
    def sol(p): M=np.c_[np.array([psf(q,xx-x-p[0],yy-y-p[1]).ravel() for x,y in zip(X,Y)]).T,np.ones(c.size)]*w[:,None]; n=np.linalg.norm(M,axis=0)+1e-9; k,_=nnls(M/n,(c.ravel()-lo+1)*w); return (c.ravel()-lo+1)*w-(M/n)@k,k/n
    def res(p): z=sol(p)[0]; return z if prior is None else np.r_[z,(np.array(p)-prior[0])/prior[1]*np.sqrt(max((z**2).mean(),1))]
    best=min((least_squares(res,z,bounds=(-.9,.9),diff_step=.02) for z in ([0,0],[.2,.2],[-.2,-.2])),key=lambda s:s.cost); return best.x,sol(best.x)[1]
def tie(st,FX,w,t,C):
    """frame tie: fitted places of the isolated field stars against Gaia; median shift in pixels, number, error"""
    a=np.array([[float(g['ra'])+(float(g['pmra'] or 0)*(t-float(g['ref_epoch'])))/3.6e6/C,float(g['dec'])+float(g['pmdec'] or 0)*(t-float(g['ref_epoch']))/3.6e6] for g in FX]); xy=w.wcs_world2pix(a,0); r=[]
    for z in st:
        d=np.hypot(xy[:,0]-z[1],xy[:,1]-z[2]); j=np.argmin(d)
        if d[j]<.7 and (d<2.5).sum()==1: r.append((z[1]-xy[j,0],z[2]-xy[j,1]))
    r=np.array(r)
    if len(r)<2: return np.zeros(2),len(r),.1
    m=np.median(r,axis=0); return m,len(r),float(max(1.25*1.483*np.median(np.abs(r-m))/np.sqrt(len(r)),.01))
if __name__=='__main__':
    out=open(H+'verdict_img.csv','w'); out.write('id,band,year,flux_before_nmgy,change_nmgy,change_mag,peak_snr,dx_E,dy_N,e_x,e_y,off,nearest_gaia_to_light,sep_nearest,verdict\n'); pt=[]; keep={}
    PR={int(k):v for k,v in json.load(open(S+'prior_shift.json')).items()} if os.path.exists(S+'prior_shift.json') else {}; SH={}; CEN=json.load(open(S+'cen.json')); rng=np.random.default_rng(5); FD=json.load(open(S+'field.json'))
    for p in sorted(CEN):
        ra0,de0,pmr,pmd,ep,sid=CEN[p]
        for b in (2,1):
            O=load(p,b)
            if O is None: print(p,b,'no pictures'); continue
            w=WCS(O['neo7']['i'].header); F=lambda v:(O[v]['n'].data.astype(float),O[v]['i'].data.astype(float)); C=np.cos(np.radians(de0)); pr='allwise'; best=None; q=None; Y={}
            n7,i7=F('neo7'); sig7=1.483*np.median(abs(i7-np.median(i7))); q,st=fitpsf(i7-np.median(i7),max(sig7*.3,1)); 
            fl=lambda x: float(x) if x not in('',None) else 0.
            def xy(g,t): a=float(g['ra'])+fl(g['pmra'])*(t-float(g['ref_epoch']))/3.6e6/C; d=float(g['dec'])+fl(g['pmdec'])*(t-float(g['ref_epoch']))/3.6e6; return w.wcs_world2pix([[a,d]],0)[0]
            G=sorted([g for g in N[p] if fl(g['g'])<19.5 or g['source_id']==sid],key=lambda g:g['source_id']!=sid); G=[G[0]]+[g for g in G[1:] if fl(g['g'])<fl(G[0]['g'])+5]
            for v0,v in zip(Vs[:-1],Vs[1:]):
                n0,i0=F(v0); n1,i1=F(v); dn=n1-n0; 
                if v0=='allwise' and np.median(n0)<4: continue
                y=np.where(dn>2,(n1*i1-n0*i0)/np.where(dn>2,dn,1),np.nan); D=y-i0; D-=np.nanmedian(D); X,Yy=xy(G[0],YR[v]); c,_,_=cut(D,X,Yy,2)
                if not np.isfinite(D[int(Yy)-6:int(Yy)+7,int(X)-6:int(X)+7]).all(): continue
                # noise: differences in rings away from the centre
                sg=1.483*np.nanmedian(abs(D)); s=np.sum(c)/(5*max(sg,1e-3)); Y[v]=(D,i0,sg)
                if best is None or s>best[0]: best=(s,v)
            if best is None: print(p,b,'no year'); continue
            s,v=best; D,i0,sg=Y[v]; D=np.nan_to_num(D); X=np.array([xy(g,YR[v]) for g in G]); FX=[g for g in FD if abs(float(g['dec'])-de0)<.045 and abs(float(g['ra'])-ra0)*C<.045]; sh,ns,es=tie(st,FX,w,YR[v] if v!='neo11' else 2017.5,C); SH.setdefault(b,[]).append((p,*sh,ns,es)); x0,y0=X[0]+sh; pos,A,e,chi=fit1(D,q,x0,y0,4,sg); A0=np.sum(cut(i0-np.median(i0),x0,y0,2)[0])/np.sum(psf(q,*[z-o for z,o in zip(cut(i0,x0,y0,2)[1:],(x0,y0))]))
            sky=w.wcs_pix2world([pos-sh,X[0]],0); dx=(sky[0][0]-sky[1][0])*C*3600; dy=(sky[0][1]-sky[1][1])*3600; e=np.hypot(e*2.75,max(es*2.75,.05)); off=np.hypot(dx,dy); so=max(np.hypot(dx*e[0],dy*e[1])/off,.05); d=np.hypot(X[:,0]+sh[0]-pos[0],X[:,1]+sh[1]-pos[1])*2.75; j=int(np.argmin(d)); snr=A/(sg*np.sqrt(4*np.pi)*q[0]); dm=2.5*np.log10(max(1+A/max(A0,1e-3),.01))
            vd='NO CHANGE' if not(snr>7 and dm>.05) else 'ON STAR' if (off<.5 or off<3*so) and j==0 else 'OFF STAR'
            out.write(f"{p},{b},{YR[v]},{A0:.0f},{A:.0f},{dm:.3f},{snr:.1f},{dx:.2f},{dy:.2f},{e[0]:.2f},{e[1]:.2f},{off:.2f},{'self' if j==0 else G[j]['source_id']},{d[j]:.2f},{vd}\n"); out.flush(); print(p,b,YR[v],vd,f'dm {dm:.2f} snr {snr:.0f} off {off:.2f} +- {so:.2f} nearest {"self" if j==0 else "other G "+G[j]["g"][:5]} tie {np.hypot(*sh)*2.75:.2f} n{ns} e{es*2.75:.2f} psf {q[0]:.2f} chi {chi:.1f}',flush=True); keep[f'{p}_{b}']=dict(D=cut(D,x0,y0,8)[0].tolist(),R=cut(i0,x0,y0,8)[0].tolist(),v=v)
            # pair test: a real isolated star's pixels put on one member of a real pair
            iso=[z for z in st if z[0]>150*sg and np.hypot(z[1]-x0,z[2]-y0)>9]; prs=[(i,k) for i in range(len(X)) for k in range(len(X)) if i!=k and 3<np.hypot(*(X[i]-X[k]))*2.75<7 and np.hypot(*(X[i]-X[0]))*2.75<20]
            if iso and prs:
                for i,k in [prs[z] for z in rng.permutation(len(prs))[:4]]:
                    z=iso[rng.integers(len(iso))]; T=X[i]+sh; ix,iy=np.round(T-np.array(z[1:3])).astype(int); T2=np.array(z[1:3])+[ix,iy]; stp,_,_=cut(i7-np.median(i7),z[1],z[2],6); D2=Y[v][0].copy(); D2=np.nan_to_num(D2); fx=.25*max(A0,A)/ (z[0]*2*np.pi*q[0]**2/(1-q[2])) if A0>0 else .1; fx=max(fx,.0); cy,cx=int(round(z[2]))+iy,int(round(z[1]))+ix
                    if min(cx,cy)<7 or max(cx,cy)>D2.shape[0]-8 or np.hypot(*(T2-[x0,y0]))<3.5 and vd!='NO CHANGE': continue
                    D2[cy-6:cy+7,cx-6:cx+7]+=stp*fx; pp,AA,ee,_=fit1(D2,q,*T2,4,sg); er=(pp-T2)*2.75; dd=np.hypot(X[:,0]+sh[0]-pp[0],X[:,1]+sh[1]-pp[1]); d2=np.hypot(X[:,0]+sh[0]-T2[0],X[:,1]+sh[1]-T2[1]); pt.append((p,b,*np.round(er,3),round(float(AA/(sg*3.5*q[0])),1),bool(np.hypot(*(pp-X[i]-sh))<np.hypot(*(pp-X[k]-sh)))))
    json.dump(SH,open(S+'shifts.json','w')); json.dump(dict(keep=keep,pairs=pt),open(S+'img_keep.json','w')); out.close(); a=np.array([[x[2],x[3],x[4],x[5]] for x in pt],float)
    for lo,hi in ((7,20),(20,60),(60,1e9)):
        m=(a[:,2]>lo)&(a[:,2]<=hi); print('pair test snr',lo,hi,'n',m.sum(),'error per axis (arcsec) median|e| %.3f, 90%% radius %.2f, right member %.0f%%'%(np.median(abs(a[m,:2])),np.percentile(np.hypot(a[m,0],a[m,1]),90),100*a[m,3].mean()) if m.sum() else '')
    print('RESULT img; sha256 verdict_img.csv',hashlib.sha256(open(H+'verdict_img.csv','rb').read()).hexdigest(),time.ctime())
