import numpy as np,pandas as pd,pickle,warnings; warnings.filterwarnings("ignore")
S='scratch/coll2/'; H='./'
mad=lambda x:1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
p=pd.read_csv(H+'data/spherex_points.csv'); sc=pickle.load(open(S+'scene.pkl','rb')); p['yr']=2000+(p.mjd-51544.5)/365.25; p['v']=np.digitize(p.yr,[2025.8,2026.35]); p['win']=np.where(p.lam.between(3.0,3.8),0,np.where(p.lam.between(4.0,5.0),1,-1)); p=p[p.win>=0].copy(); p['R']=p.F/p.F0; p['eR']=np.hypot(p.e/p.F0,0.04)
for it in range(3):       # gain of every image from the comparison stars (needs ten or more)
    c=p[(p.k>=12)&(p.F0>1)&(p.eR<0.25)]; m=c.groupby(['k','win']).R.median(); q=c.R/ [m[(a,b)] for a,b in zip(c.k,c.win)]; gn=q.groupby([c.det,c.mjd]).agg(['median','size']); gn.loc[gn['size']<10,'median']=np.nan
    f=np.array([gn['median'].get((a,b),np.nan) for a,b in zip(p.det,p.mjd)]); f=np.where(np.isfinite(f),f,1); p['R']/=f; p['eR']/=f
print('images',len(gn),'gain scatter %.3f'%gn['median'].std(),'images with <10 comparison stars',int(gn['median'].isna().sum()))
K=sorted(p.k.unique()); V=np.full((102,2,3),np.nan); E=V.copy(); N=np.zeros((102,2,3),int); Y=V.copy()
for (k,w,v),g in p.groupby(['k','win','v']):
    if len(g)<3: continue
    r,e=g.R.values,g.eR.values; med=np.median(r); s=max(mad(r),np.median(e)*0.7); u=np.abs(r-med)<4*np.maximum(s,e); wt=1/(e[u]**2+max(s**2-np.median(e)**2,0)); V[k,w,v]=np.sum(wt*r[u])/wt.sum(); E[k,w,v]=max(wt.sum()**-.5,s/np.sqrt(u.sum())); N[k,w,v]=u.sum(); Y[k,w,v]=g.yr.mean()
W=[np.load(S+'ser_w%d.npz'%b) for b in (1,2)]; ref=[W[w]['med'] for w in (0,1)]; last=[]; 
for w in (0,1): F,e=W[w]['F'][:,-4:],W[w]['E'][:,-4:]; last.append((np.nansum(F/e**2,1)/np.nansum(1/e**2*np.isfinite(F),1),np.nansum(1/e**2*np.isfinite(F),1)**-.5))
rows=[]; out={}
for w in (0,1):
    c=[k for k in range(12,102) if ref[w][k]>0.8 and np.isfinite(V[k,w]).sum()>=2]; mv=np.nanmedian(V[c,w]/np.nanmean(V[c,w],1,keepdims=True),0); V[:,w]/=mv; E[:,w]/=mv
    mean=np.nanmean(V[c,w],1,keepdims=True); d=(V[c,w]-mean)*np.sqrt(3/2); x=np.abs(d/E[c,w]); 
    flo=np.linspace(0,0.2,81); best=min(flo,key=lambda f:abs(np.nanmedian(np.abs(d)/np.hypot(E[c,w],f))-0.6745)); E[:,w]=np.hypot(E[:,w],best); z=(d/E[c,w]).ravel(); z=z[np.isfinite(z)]
    zero=np.nanmedian(mean[:,0]/(last[w][0][c]/ref[w][c])); st=mean[:,0]/(last[w][0][c]/ref[w][c])/zero; step=mad(st)
    print('window',w,'comparison stars',len(c),'floor %.3f'%best,'|z|>3: %.1f%%'%(100*np.mean(np.abs(z)>3)),'>5: %.1f%%'%(100*np.mean(np.abs(z)>5)),'WISE to SPHEREx zero %.3f star-to-star scatter %.3f'%(zero,step))
    for k in range(12):
        r,e=V[k,w],E[k,w]; fl=r/zero*ref[w][k]; fe=e/zero*ref[w][k]; ok=np.isfinite(r); pr=[(r[b]-r[a])/np.hypot(e[a],e[b]) for a,b in ((0,1),(1,2),(0,2))]; l=last[w][0][k]; q=np.nanmean(fl)/l; 
        rows.append(dict(star='S%02d'%(k+1),win=['3.0-3.8','4.0-5.0'][w],f1=fl[0],e1=fe[0],n1=N[k,w,0],f2=fl[1],e2=fe[1],n2=N[k,w,1],f3=fl[2],e3=fe[2],n3=N[k,w,2],z12=pr[0],z23=pr[1],z13=pr[2],wise_last=l,ratio=q,zstep=(q-1)/np.hypot(step,last[w][1][k]/l),y1=Y[k,w,0],y2=Y[k,w,1],y3=Y[k,w,2]))
t=pd.DataFrame(rows); t.to_csv(H+'data/spherex_visits.csv',index=False); print(t.drop(columns=['y1','y2','y3']).round(2).to_string(index=False))
