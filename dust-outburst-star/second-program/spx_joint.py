"""Second SPHEREx version: all images of a window together; neighbours within 13 arcsec get one free constant each (start: WISE), the star one value per half-year. Also the blend total (star + neighbours within 7 arcsec), which does not depend on how the light is shared."""
import sys,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'./code')
import numpy as np,pandas as pd,glob,pickle,os
import spx_fit as q; from spx_fit import S,H,g,sc,ids,kind,X,ew1,T,CAL,ev,sed,BAD,refs,fits,WCS
W=[np.load(S+'ser_w%d.npz'%b) for b in (1,2)]
def use(k): z=sc['star'][k]; return kind[k]<2 and np.isfinite(z['F1']+z['F2']) and z['F1']>0 and z['F2']>0 and (k<12 or z['F1']>0.9)
if __name__=='__main__' and 'collect' in sys.argv:
    pt=pd.read_csv(H+'data/spherex_points.csv'); KEY=set(zip(pt.k,np.round(pt.mjd,6),pt.det)); ST={}
    for n,f in enumerate(sorted(glob.glob(S+'spx/2*.part'))+sorted(glob.glob(S+'spx3/2*.part'))):
        D=os.path.basename(f)[-7:-5]; z=q.image(f,only=(2,) if 'spx3' in f else None)
        if z is None: continue
        sh=z[1]; h=fits.open(f,ignore_missing_simple=True); H1=h[1].header; a=h[1].data.astype(float); a[(h[2].data&BAD)!=0]=np.nan; w=WCS(H1); mjd=H1['MJD-AVG']; dt=2000+(mjd-51544.5)/365.25-2017.5
        XY=np.array(w.all_world2pix(g.ra+(g.pmra.fillna(0)*dt/3.6e6)/np.cos(np.radians(g.dec)),g.dec+g.pmdec.fillna(0)*dt/3.6e6,0)).T+sh; ox,oy=1-H1['CRPIX1A'],1-H1['CRPIX2A']; a*=abs(np.linalg.det(w.pixel_scale_matrix))*(np.pi/180)**2*1e9
        for r in z[0]:
            k,lam=r[0],r[3]
            if lam<3.0 or lam>5.0 or 3.8<lam<4.0 and k>=12 or not use(k): continue
            i=ids[k]; x,y=XY[i]; X0,Y0=int(round(x)),int(round(y)); ys,xs=np.mgrid[Y0-4:Y0+5,X0-4:X0+5]; m=(np.hypot(xs-x,ys-y)<3.3)&(xs>=0)&(ys>=0)&(xs<a.shape[1])&(ys<a.shape[0]); ys,xs=ys[m],xs[m]; v=a[ys,xs]; u=np.isfinite(v); ys,xs,v=ys[u],xs[u],v[u]
            s=sc['star'][k]; fix=np.zeros(len(v)); C={}
            for j in T.query_ball_point(X[i]*3600,46):
                if j==i or j in s['inner'] or (kind[k]==1 and not sc['bright'][j]): continue
                if j in s['nb1']: fl=sed(s['nb1'][j],s['nb2'].get(j,s['nb1'][j]/1.8),lam)
                elif ew1[j]<ew1[i]+5.5: f0=309.54e3*10**(-0.4*ew1[j]); fl=sed(f0,f0/1.8,lam)
                else: continue
                p=fl*ev(D,XY[j,0]+ox,XY[j,1]+oy,xs-XY[j,0],ys-XY[j,1]); d=np.hypot(*(X[j]-X[i]))*3600
                if d<13 and fl>0.08*sed(s['F1'],s['F2'],lam): C[j]=p
                else: fix+=p
            ST.setdefault(k,[]).append((lam,mjd,D,v.astype(np.float32),(sed(s['F1'],s['F2'],lam)*ev(D,x+ox,y+oy,xs-x,ys-y)).astype(np.float32),fix.astype(np.float32),{j:c.astype(np.float32) for j,c in C.items()},(xs-x).astype(np.float32),(ys-y).astype(np.float32),x+ox,y+oy,np.linalg.inv(w.pixel_scale_matrix)@np.diag([1/3600,1/3600])))
    pickle.dump(ST,open(S+'spx_patches.pkl','wb')); print('RESULT collected',len(ST)); sys.exit()
def solve(L,wl,sig=0.15):
    L=[r for r in L if wl[0]<=r[0]<wl[1]]; vis=[int(np.digitize(2000+(r[1]-51544.5)/365.25,[2025.8,2026.35])) for r in L]; J=sorted(set(j for r in L for j in r[6])); nc=3+len(J)
    if len(L)<5: return None
    A=[];Y=[];E=[]
    for n,(r,v) in enumerate(zip(L,vis)):
        a=np.zeros((len(r[3]),nc)); a[:,v]=r[4]
        for j,c in r[6].items(): a[:,3+J.index(j)]=c
        A.append(a);Y.append(r[3]-r[5]);E.append(np.full(len(a),n))
    A=np.concatenate(A);Y=np.concatenate(Y).astype(float);E=np.concatenate(E); mod=np.abs(A.sum(1)); good=np.ones(len(Y),bool); pr=np.r_[np.zeros(3),np.ones(len(J))]; pi=np.r_[np.full(3,1e-9),np.full(len(J),1/sig**2)]
    for it in range(4):
        w=good/(0.02**2+(0.04*mod)**2); sw=np.bincount(E,w)+1e-12; Ac=A-np.stack([np.bincount(E,w*A[:,c]) for c in range(nc)],1)[E]/sw[E][:,None]; Yc=Y-(np.bincount(E,w*Y)/sw)[E]; N=(Ac*w[:,None]).T@Ac+np.diag(pi); p=np.linalg.solve(N,(Ac*w[:,None]).T@Yc+pi*pr); r=(Yc-Ac@p)*np.sqrt(1/(0.02**2+(0.04*mod)**2)); s=1.4826*np.median(np.abs(r[good])); good=np.abs(r)<4.5*s
    C=np.linalg.inv(N/s**2+np.diag(pi)*(1-1/s**2)); e=np.sqrt(np.diag(C)); n=np.bincount(vis,minlength=3); p[:3][n<2]=np.nan; return p,e,J,n,s
if __name__=='__main__':
    ST=pickle.load(open(S+'spx_patches.pkl','rb')); last=[np.nansum(z['F'][:,-4:]/z['E'][:,-4:]**2,1)/np.nansum(1/z['E'][:,-4:]**2,1) for z in W]; sig=float(sys.argv[1]) if len(sys.argv)>1 else 0.15; rows=[]
    for wi,(wl,nm) in enumerate((((3.0,3.8),'3.0-3.8'),((4.0,5.0),'4.0-5.0'))):
        R={}
        for k,L in ST.items():
            o=solve(L,wl,sig)
            if o is None: continue
            p,e,J,n,s=o; z=sc['star'][k]; F0=z['F%d'%(wi+1)]; near=[j for j in J if np.hypot(*(X[j]-X[ids[k]]))*3600<7]; nb=sum(p[3+J.index(j)]*z['nb%d'%(wi+1)].get(j,0) for j in near); nbw=sum(z['nb%d'%(wi+1)].get(j,0) for j in near); R[k]=dict(f=p[:3]*F0,e=e[:3]*F0,n=n,tot=p[:3]*F0+nb,wtot=last[wi][k]+nbw,nbw=nbw,nb=nb,wl=last[wi][k])
        c=[k for k in R if k>=12 and np.isfinite(R[k]['f']).all()]; v=np.array([np.nanmedian([R[k]['f'][j]/np.nanmean(R[k]['f']) for k in c]) for j in range(3)]); 
        res=np.array([(R[k]['f']/v-np.nanmean(R[k]['f']/v))*np.sqrt(1.5) for k in c]); fr=np.array([R[k]['e'] for k in c]); lv=np.array([R[k]['f'].mean()+0.5*abs(R[k]['nb']) for k in c])[:,None]
        flo=min(np.linspace(0,.15,151),key=lambda f:abs(np.median(np.abs(res)/np.hypot(fr,f*lv))-.6745)); zz=np.abs(res/np.hypot(fr,flo*lv)); zt=np.array([np.mean(R[k]['tot']/v)/R[k]['wtot'] for k in c]); z0=np.median(zt); st=1.4826*np.median(np.abs(zt-z0)); zf=np.array([np.mean(R[k]['f']/v)/R[k]['wl'] for k in c])/z0; sf=1.4826*np.median(np.abs(zf-np.median(zf)))
        print('window',nm,'n comp',len(c),'floor %.3f of (star + half the near neighbours)'%flo,'|z|>3 %.1f%% >5 %.1f%%'%(100*(zz>3).mean(),100*(zz>5).mean()),'zero %.3f; blend total SPHEREx/WISE scatter %.3f; star alone scatter %.3f'%(z0,st,sf))
        cr=[k for k in c+list(range(12)) if k in R and k!=5 and R[k]['nb']>R[k]['f'].mean()]; dd=np.array([(R[k]['f'][2]/v[2]-R[k]['f'][0]/v[0])/(np.mean(R[k]['f'])+R[k]['nb']) for k in cr]); r=R[5]; print('   crowded stars (near neighbours brighter than the star) n %d: July 2026 - July 2025 over blend total: scatter %.3f, largest %.3f; S06: %.3f'%(len(cr),1.4826*np.median(np.abs(dd-np.median(dd))),np.nanmax(np.abs(dd)),(r['f'][2]/v[2]-r['f'][0]/v[0])/(r['f'].mean()+r['nb'])))
        for k in range(12):
            if k not in R: rows.append(dict(star='S%02d'%(k+1),win=nm)); continue
            r=R[k]; f=r['f']/v/z0; e=np.hypot(r['e'],flo*(np.nanmean(r['f'])+0.5*abs(r['nb'])))/z0; t=np.nanmean(r['tot']/v)/z0; d=lambda a,b:(f[b]-f[a])/np.hypot(e[a],e[b])
            rows.append(dict(star='S%02d'%(k+1),win=nm,f1=f[0],e1=e[0],f2=f[1],e2=e[1],f3=f[2],e3=e[2],n1=r['n'][0],n2=r['n'][1],n3=r['n'][2],z12=d(0,1),z23=d(1,2),z13=d(0,2),wise_last=r['wl'],blend_spx=t,blend_wise=r['wtot'],blend_ratio=t/r['wtot'],zblend=(t/r['wtot']-1)/st,nb_scale=r['nb']/z0/r['nbw'] if r['nbw'] else np.nan))
    t=pd.DataFrame(rows); t.to_csv(H+'data/spherex_joint.csv',index=False); print(t.round(2).to_string(index=False))
    k=5; print('S06 by wavelength (joint, mJy, not re-zeroed):')
    for a,b in ((3.0,3.4),(3.4,3.8),(3.8,4.1),(4.1,4.4),(4.4,4.7),(4.7,5.0)):
        o=solve(ST[k],(a,b),sig)
        if o: l=(a+b)/2; F0=float(sed(sc['star'][k]['F1'],sc['star'][k]['F2'],l)); print('  %.1f-%.1f'%(a,b),' '.join('%.2f+-%.2f(%d)'%(o[0][j]*F0,o[1][j]*F0,o[3][j]) for j in range(3)))

    # where does the July 2026 minus July 2025 light sit?  same season, same roll; star and neighbours constant, the change at a free place
    def chi(k,off,wl=(4.0,5.0),w0=None):
        L=[r for r in ST[k] if wl[0]<=r[0]<wl[1]]; vis=[int(np.digitize(2000+(r[1]-51544.5)/365.25,[2025.8,2026.35])) for r in L]; J=sorted(set(j for r in L for j in r[6])); A=[];Y=[];E=[]
        for n,(r,v) in enumerate(zip(L,vis)):
            a=np.zeros((len(r[3]),3+len(J))); a[:,0]=r[4]
            if v==1: a[:,1]=r[4]
            if v==2: d=r[11]@np.array(off); F0=float(sed(sc['star'][k]['F1'],sc['star'][k]['F2'],r[0])); a[:,2]=F0*ev(r[2],r[9],r[10],r[7]-d[0],r[8]-d[1])
            for j,c in r[6].items(): a[:,3+J.index(j)]=c
            A.append(a);Y.append(r[3]-r[5]);E.append(np.full(len(a),n))
        A=np.concatenate(A);Y=np.concatenate(Y).astype(float);E=np.concatenate(E); mod=np.abs(A[:,0]+A[:,3:].sum(1)); pr=np.r_[np.zeros(3),np.ones(len(J))]; pi=np.r_[np.full(3,1e-9),np.full(len(J),1/.15**2)]; keep=w0 is None
        for it in range(3 if keep else 1):
            if w0 is None: w=1/(0.02**2+(0.04*mod)**2) if it==0 else w*(np.abs(r_)<4.5)
            else: w=w0
            sw=np.bincount(E,w)+1e-12; Ac=A-np.stack([np.bincount(E,w*A[:,c]) for c in range(A.shape[1])],1)[E]/sw[E][:,None]; Yc=Y-(np.bincount(E,w*Y)/sw)[E]; N=(Ac*w[:,None]).T@Ac+np.diag(pi); p=np.linalg.solve(N,(Ac*w[:,None]).T@Yc+pi*pr); r0=(Yc-Ac@p)*np.sqrt(w); 
            if keep: s=1.4826*np.median(np.abs(r0[w>0])); r_=r0/s
            if keep and it==2: w=w/s**2
        return float((w*(Yc-Ac@p)**2).sum()),p[2],w
    k=5; c0,a0,w0=chi(k,(0,0)); G=np.arange(-8,8.1,1.); M=np.array([[chi(k,(e,n),w0=w0)[0] for e in G] for n in G]); n,e=np.unravel_index(M.argmin(),M.shape); print('S06 July 2026 - July 2025 at 4-5 um: best place E %.0f N %.0f, chi2 gain there %.1f; at the star %.1f above the best'%(G[e],G[n],0-(M.min()-max(M.max(),M.min())),chi(k,(0,0),w0=w0)[0]-M.min()))
    from scipy.optimize import minimize
    o=minimize(lambda q:chi(k,q,w0=w0)[0],(G[e],G[n]),method='Nelder-Mead',options=dict(xatol=.05,fatol=.05,maxiter=80)); h=.5; H2=[(chi(k,o.x+h*np.eye(2)[a],w0=w0)[0]+chi(k,o.x-h*np.eye(2)[a],w0=w0)[0]-2*o.fun)/h**2 for a in (0,1)]; print('  fitted place E %.2f +- %.2f, N %.2f +- %.2f arcsec'%(o.x[0],np.sqrt(2/max(H2[0],1e-3)),o.x[1],np.sqrt(2/max(H2[1],1e-3))))
