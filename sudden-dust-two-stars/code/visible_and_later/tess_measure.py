"""TESS full frame images (12 per sector) at TYC 3137-2851-1: the 45 x 45 pixel scene is fitted with all Gaia stars and one beam shape per picture; the stars of similar brightness give the honest error."""
import json,glob,sys,csv,io,os,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.wcs import WCS; from astropy.io import fits; from scipy.optimize import least_squares
sys.path.insert(0,'astronomy-planets/code'); A,D=299.581639,37.852756
f='gaia_nb_J195819.csv'
if not os.path.exists(f):
    import tapr; t=tapr.q(f"select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,phot_rp_mean_mag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{A},{D},0.2)) and phot_g_mean_mag<17",20000,4,60); assert not t.startswith('ERR'),t[:200]; open(f,'w').write(t)
R=[r for r in csv.DictReader(open(f)) if r['phot_g_mean_mag']]; F=lambda x,d=0.: float(x) if x not in('','nan') else d
P=np.array([[F(r['ra']),F(r['dec']),F(r['phot_g_mean_mag']),F(r['bp_rp'],1.)] for r in R]); T=P[:,2]-.00522555*P[:,3]**3+.0891337*P[:,3]**2-.633923*P[:,3]+.0324473; it=np.argmin(np.hypot((P[:,0]-A)*np.cos(np.radians(D)),P[:,1]-D)); print('Gaia stars',len(P),'target T %.2f'%T[it],flush=True)
sep=np.hypot((P[:,0]-A)*np.cos(np.radians(D)),P[:,1]-D)*3600; print('bright neighbours (arcsec, T):',[(round(s),round(t,1)) for s,t in sorted(zip(sep,T)) if t<11.5 and s<460][:12])
yy,xx=np.mgrid[:29,:29]; OUT=[]
def beam(p,x,y):
    dx,dy=xx-x,yy-y; c,s=np.cos(p[2]),np.sin(p[2]); u,v=(c*dx+s*dy)/p[0],(-s*dx+c*dy)/p[1]; r=u*u+v*v; g=(1+r/p[3])**(-p[3]); return g/(np.pi*p[0]*p[1]*p[3]/(p[3]-1))
for fn in sorted(glob.glob('ffi/J195819_s*.npz')):
    z=np.load(fn); M=json.loads(str(z['M'])); S=int(fn[-7:-4]); res=[]
    for I,m in list(zip(z['I'][:,8:37,8:37],M))[::2]:
        if m['q'] not in('0',0): continue
        h=fits.Header(); 
        for k,v in m['wcs'].items():
            try: h[k]=int(v) if k.endswith('ORDER') else float(v)
            except ValueError: h[k]=v
        w=WCS(h); xy=np.array(w.all_world2pix(P[:,0],P[:,1],0)).T-[m['c0']+8,m['r0']+8]; o=(xy[:,0]>-4)&(xy[:,0]<33)&(xy[:,1]>-4)&(xy[:,1]<33); idx=np.where(o)[0]; X=xy[o]; tt=T[o]; free=[i for i,k in enumerate(idx) if T[k]<14.6 and 1<X[i,0]<27 and 1<X[i,1]<27]; fx=[i for i in range(len(idx)) if i not in free]; good=np.isfinite(I)&(I<np.nanpercentile(I,99.95)+1e9)
        fl=10**(-.4*(tt-10))
        def design(p):
            L=[beam(p,X[i,0]+p[4],X[i,1]+p[5]) for i in range(len(idx))]; cols=[L[i]*fl[i] for i in free]+[sum(L[i]*fl[i] for i in fx),np.ones((29,29)),(xx-14)/14.,(yy-14)/14.,((xx-14)/14.)**2,((yy-14)/14.)**2,(xx-14)*(yy-14)/196.]; return np.array([c[good] for c in cols]).T
        sg=np.sqrt(np.maximum(I[good],1)/ (1425 if S<27 else 475 if S<56 else 158)+4+(.012*np.maximum(I[good]-np.nanmedian(I),0))**2)
        def fit(p,full=False):
            B=design(p)/sg[:,None]; y=I[good]/sg; c=np.linalg.lstsq(B,y,rcond=1e-10)[0]; r=y-B@c; return (c,r) if full else np.clip(r,-8,8)
        try: q=least_squares(fit,[.85,.75,.3,2.5,0,0],bounds=([.3,.3,-3.2,1.2,-.6,-.6],[2.5,2.5,3.2,12,.6,.6]),max_nfev=14,x_scale=[.2,.2,.5,1,.2,.2])
        except Exception as e: continue
        c,r=fit(q.x,True); res.append(dict(zip([int(idx[i]) for i in free],c[:len(free)]))); chi=np.sqrt(np.mean(np.clip(r,-8,8)**2))
    if len(res)<3: print(S,'too few good frames'); continue
    ks=[k for k in res[0] if all(k in r for r in res)]; V=np.array([[r[k] for k in ks] for r in res]); OUT.append((S,np.mean([m['t'] for m in M]),{k:(float(np.median(V[:,j])),float(1.25*np.std(V[:,j])/np.sqrt(len(V)))) for j,k in enumerate(ks)})); print('S%d frames %d stars %d target %.4f (frame scatter %.1f%%) last beam %s misfit %.1f'%(S,len(res),len(ks),np.median(V[:,ks.index(it)]),100*np.std(V[:,ks.index(it)])/np.median(V[:,ks.index(it)]),np.round(q.x[:4],2),chi),flush=True)
json.dump([(int(o[0]),float(o[1]),{int(k):v for k,v in o[2].items()}) for o in OUT],open('tess_raw.json','w'))
C=[k for k in OUT[0][2] if k!=it and all(k in o[2] and o[2][k][0]>0 for o in OUT) and T[k]<14.]; Y=np.log(np.array([[o[2][k][0] for k in [it]+C] for o in OUT])); late=[i for i,o in enumerate(OUT) if o[0]>=41]
for r in range(4):
    m=np.median(Y[:,1:],axis=1); Z=Y-m[:,None]; Z=Z-np.median(Z[late],axis=0); sc=np.std(Z[:,1:],axis=0); keep=[j for j in range(len(C)) if sc[j]<.08]; C=[C[j] for j in keep]; Y=Y[:,[0]+[j+1 for j in keep]]
m=np.median(Y[:,1:],axis=1); Z=Y-m[:,None]; Z=Z-np.median(Z[late],axis=0); L=[j for j in range(len(C)) if abs(T[C[j]]-T[it])<1.2]; print('comparison stars',len(C),'like the target',len(L)); W=[]
for i,o in enumerate(OUT):
    c=100*Z[i,1:][L]; W.append((int(o[0]),2000+(o[1]+2457000-2451545)/365.25,float(100*Z[i,0]),float(1.4826*np.median(abs(c-np.median(c))))));  print('S%d %.2f target %+.1f%%; scatter of stars like it %.1f%%'%W[-1])
json.dump(W,open('tess_out.json','w'))
