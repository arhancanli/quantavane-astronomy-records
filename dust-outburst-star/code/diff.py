"""difference pictures: where is the new infrared light, to a fraction of an arcsecond; forced difference light curves for the target, neighbours and 20 control stars"""
import numpy as np,csv,math,json; from scipy.ndimage import shift as sh,gaussian_filter; from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Z=np.load('data/stacks.npz'); PX=1.375; N=241; c0=120.; f=lambda s:float(s) if s not in('','null') else np.nan
R=list(csv.DictReader(open('data/near2am.csv'))); ep=0
G=[((f(r['ra'])-197.1699196)*math.cos(math.radians(60.49585))*3600,(f(r['dec'])+60.4958503)*3600,f(r['phot_g_mean_mag']),f(r['phot_rp_mean_mag']),r['source_id']) for r in R]
yy,xx=np.mgrid[:N,:N]; pos=lambda dx,dy:(c0-dx/PX,c0+dy/PX)   # east is left
yr=lambda t:2000+(t-51544.5)/365.25
def gfit(im,dx,dy,rad=8.,fw=None,err=None):
    x,y=pos(dx,dy); m=np.hypot(xx-x,yy-y)<rad/PX; X,Y,D=xx[m],yy[m],im[m]; ok=np.isfinite(D); X,Y,D=X[ok],Y[ok],D[ok]
    def mod(p): s=abs(p[4]); return p[0]*np.exp(-((X-p[1])**2+(Y-p[2])**2)/2/s**2)+p[3]
    p0=[np.nanmax(D)-np.median(D),x,y,np.median(D),6.2/2.355/PX]; r=least_squares(lambda p:mod(p)-D,p0,loss='soft_l1',f_scale=1.5*np.std(D-mod(p0))+1e-9); p=r.x
    try: C=np.linalg.inv(r.jac.T@r.jac)*2*r.cost/max(1,len(D)/4-5); e=np.sqrt(np.diag(C))*PX
    except Exception: e=np.full(5,np.nan)
    return -(p[1]-c0)*PX,(p[2]-c0)*PX,p[0],abs(p[4])*2.355*PX,e[1],e[2]
OUT={}
for b in (1,2):
    W=Z[f'w{b}'].astype(float); t=yr(Z[f't{b}']); n=Z[f'n{b}']; season=(np.round((t-.1)*2).astype(int)%2)
    # field stars for registration: bright, isolated in the first deep stack
    ref=np.nanmean(W[(t>2014)&(t<2018.9)],0); ref=np.where(np.isfinite(ref),ref,0); pk=(ref==__import__('scipy.ndimage').ndimage.maximum_filter(ref,9))&(ref>0); ys,xs=np.where(pk); a=ref[ys,xs]; o=np.argsort(a)[::-1]; ys,xs,a=ys[o],xs[o],a[o]
    st=[(x,y,v) for x,y,v in zip(xs,ys,a) if 14<x<N-14 and 14<y<N-14 and np.hypot(x-c0,y-c0)>14 and v>25*1.48*np.median(abs(ref-np.median(ref)))/5 and not any(np.hypot(x-u,y-w)<11 and vv>.35*v for u,w,vv in zip(xs,ys,a) if (u,w)!=(x,y))][2:45]
    # register each epoch on the reference of its own season (scan direction flips by 180 deg)
    D=np.full(W.shape,np.nan); REF={}
    for s in (0,1):
        k=(season==s)&(t>2014)&(t<2018.95); REF[s]=np.nanmean(W[k],0); REF[s]=np.where(np.isfinite(REF[s]),REF[s],0)
    for i in range(len(t)):
        rf=REF[season[i]]; im=np.where(np.isfinite(W[i]),W[i],0); q=[]
        for x,y,v in st:
            sl=np.s_[y-5:y+6,x-5:x+6]; r0=rf[sl]; gy,gx=np.gradient(rf); A=np.c_[r0.ravel(),-gx[sl].ravel(),-gy[sl].ravel(),np.ones(121)]; p=np.linalg.lstsq(A,im[sl].ravel(),rcond=None)[0]
            if p[0]>.5: q.append((p[0],p[1]/p[0],p[2]/p[0]))
        q=np.array(q); sc,dx,dy=np.median(q,0); D[i]=sh(im,(-dy,-dx),order=3)/sc-rf; OUT.setdefault(f'reg{b}',[]).append((round(float(t[i]),2),round(float(sc),3),round(dx*PX,2),round(dy*PX,2)))
    # exclude the epoch itself from its reference for the quiet years
    for i in np.where((t>2014)&(t<2018.95))[0]:
        m=((season==season[i])&(t>2014)&(t<2018.95)).sum(); D[i]*=m/(m-1) if m>1 else 1
    sm=[gaussian_filter(np.where(np.isfinite(d),d,0),6.2/2.355/PX) for d in D]; norm=2.  # matched filter height -> peak of a point source
    def lc(dx,dy): x,y=pos(dx,dy); x,y=int(round(x)),int(round(y)); return np.array([2*s[y-1:y+2,x-1:x+2].mean() for s in sm])
    ZP=20.; pk2mag=lambda p:ZP-2.5*np.log10(p*2*np.pi*(6.2/2.355/PX)**2)
    quiet=(t>2014)&(t<2018.95); hot=(t>2019.3)
    print(f'== W{b}: {len(st)} registration stars; reg spread',np.round(np.std([r[2:] for r in OUT[f"reg{b}"]],0),2))
    T0=lc(0,0); OUT[f'lc{b}']=[(round(float(a),2),float(v)) for a,v in zip(t,T0)]
    # bright-neighbour flux as unit
    print('target diff (peak units):',' '.join(f'{a:.1f}:{v:.1f}' for a,v in zip(t,T0)))
    # controls: 20 random Gaia stars with G 14.5-16.5 or bright in WISE between 20 and 110 arcsec
    rng=np.random.default_rng(1); cand=[g for g in G if 15<np.hypot(g[0],g[1])<118 and 14.3<g[2]<16.6]; ch=[cand[i] for i in rng.permutation(len(cand))[:20]]; cv=np.array([lc(g[0],g[1]) for g in ch]); step=np.median(cv[:,hot][:,:4],1)-np.median(cv[:,quiet],1); sT=np.median(T0[hot][:4])-np.median(T0[quiet]); print('controls n',len(ch),'step after 2019.3: sorted',np.round(np.sort(step),1),'| target step %.1f'%sT); OUT[f'ctrl{b}']=cv.tolist()
    for g in G:
        if np.hypot(g[0],g[1])<5.7 and g[2]<21: v=lc(g[0],g[1]); print('  at Gaia star %+.1f %+.1f G%.1f step %.1f'%(g[0],g[1],g[2],np.median(v[hot][:4])-np.median(v[quiet])))
    # position of the new light, epoch by epoch and in the mean
    for lab,k in [('mean 2019.5-2021.0',(t>2019.3)&(t<2021.2)),('mean 2021-2024.6',t>2021.2)]+[('%.2f'%t[i],np.arange(len(t))==i) for i in np.where(hot)[0]]:
        if not k.any(): continue
        m=np.nanmean(D[k],0); r=gfit(m,0,0); print('  new light',lab,'at dE %+.2f dN %+.2f (fit err %.2f %.2f) peak %.1f FWHM %.1f'%(r[0],r[1],r[4],r[5],r[2],r[3])); OUT.setdefault(f'pos{b}',[]).append((lab,*map(float,r)))
    # calibration of positions: isolated Gaia stars in the plain stack fitted the same way
    q=[]
    for g in G:
        d=np.hypot(g[0],g[1])
        if d<12 or d>115 or not g[3]<15.6: continue
        if any((h is not g) and np.hypot(h[0]-g[0],h[1]-g[1])<9 and h[3]<g[3]+2 for h in G): continue
        r=gfit(ref,g[0],g[1],7); 
        if 4.5<r[3]<9: q.append((r[0]-g[0],r[1]-g[1]))
    q=np.array(q); print('  frame check: WISE minus Gaia for',len(q),'isolated stars: median %+.2f %+.2f, scatter %.2f %.2f'%(*np.median(q,0),*(1.48*np.median(abs(q-np.median(q,0)),0)))); OUT[f'frame{b}']=np.median(q,0).tolist()
    np.savez_compressed(f'data/diff{b}.npz',D=D,t=t,ref=ref)
    fig,a=plt.subplots(1,4,figsize=(19,5)); pr=[(ref,'mean 2014-18'),(np.nanmean(D[quiet][-2:],0),'2018 minus mean'),(np.nanmean(D[(t>2019.3)&(t<2021.2)],0),'2019.5-2021 minus 2014-18'),(np.nanmean(D[t>2022.5],0),'2022.5+ minus 2014-18')]; vm=np.nanmax(pr[2][0][105:136,105:136])
    for ax,(im,l) in zip(a,pr): ax.imshow(im,origin='lower',cmap='gray_r',extent=[120*PX,-120*PX,-120*PX,120*PX],vmin=-.4*vm,vmax=vm*(3 if 'mean 2014' in l and 'minus' not in l else 1)); ax.set_title(f'W{b} '+l); ax.plot([0],[0],'r+',ms=16); ax.set_xlim(80,-80); ax.set_ylim(-80,80)
    plt.tight_layout(); plt.savefig(f'results/diff_w{b}.png',dpi=65); plt.close()
json.dump(OUT,open('data/diff.json','w'))
