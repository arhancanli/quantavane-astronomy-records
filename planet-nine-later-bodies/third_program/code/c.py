import sys,functools; print=functools.partial(print,flush=True); exec(open('code/b.py').read().split("if __name__")[0]); from scipy.ndimage import gaussian_filter1d; from scipy.stats import beta as BT; import matplotlib; matplotlib.use('Agg'); import matplotlib.image as mi
r30=rr>30; since=jd>Time('2016-01-01').jd; old=jd<J21; c80=(rr>30)&(rr<80); J=lambda x:1/x; S9=NEW+['2014 WB556']
# three bodies of 2026 whose second oppositions are only in public deposits (elements from the deposits / JPL)
X3=['2026 BT17','2026 DE92','2026 HZ21']; B['2026 BT17'].update(a=236.36,e=1-42.24/236.36); B['2026 DE92'].update(a=762.6,e=1-50.853/762.6)
AL=OLD+S9+X3; T={n:throw(B[n],200000) for n in AL}; vpd=lambda n: np.degrees(B[n]['vp'])
HO={lat:{n:hist(T[n],Cov(r30&old,lat)) for n in OLD} for lat in (0,1)}; HN={'raw all':{n:hist(T[n],Cov(r30,0)) for n in S9+X3},'lat all':{n:hist(T[n],Cov(r30,1)) for n in S9+X3},'lat since2016':{n:hist(T[n],Cov(c80&since,1)) for n in S9+X3}}
print('start',flush=True); print('new three:',[(n,round(vpd(n)),round(np.degrees(B[n]['om']))) for n in X3])
# (1) rule that needs only the 2021 paper: the printed side (7.5 to 118.2 deg), share s unknown, learned from the 11, tested on the new
g=110.7/360; w=(BC>D(7.5))&(BC<D(118.2)); fr=lambda H:(H.sum(1)*w).sum()*g/ (w.sum()/NBIN) if 0 else (H.sum(1)*w).sum(); s=np.linspace(.0005,.9995,2000)
def lk(s,e,inn): ci,co=e/g,(1-e)/(1-g); z=s*ci+(1-s)*co; return s*ci/z if inn else (1-s)*co/z
def win(H0,H1,new):
    p=np.ones_like(s)
    for n in OLD: p*=lk(s,fr(H0[n]),7.4<=vpd(n)<=118.3)
    shrink=1/s/np.sqrt(s) # window drawn around the data: two order statistics fall on its edges
    out=[]
    for pr in (p,p*0+np.exp(np.log(p)-2*np.log(s))):
        q=pr/pr.sum(); l=np.ones_like(s); l0=1.
        for n in new: inn=7.4<=vpd(n)<=118.3; l=l*lk(s,fr(H1[n]),inn); e=fr(H1[n]); l0*=e if inn else 1-e
        out.append(1/((q*l).sum()/l0)); 
    return out
for k,h in HN.items(): 
    lat=0 if 'raw' in k else 1; print('RULE 2021 (window) coverage %-13s against: eight %.0f, with edge allowance %.0f | seven %.0f %.0f | nine %.0f %.0f | with the three of 2026: %.0f %.0f'%(k,*win(HO[lat],h,NEW),*win(HO[lat],h,[n for n in NEW if '35' not in n]),*win(HO[lat],h,S9),*win(HO[lat],h,NEW+X3)))
# (2) old against new without any model: labels exchanged
v=np.array([B[n]['vp'] for n in OLD+NEW]); O=np.array([B[n]['om'] for n in OLD+NEW]); si=np.sin([B[n]['i'] for n in OLD+NEW])
def near(vv,k): z=np.sort(wr(vv)); n=len(z); m=n-1; arcs=[(wr(z[(i+m-1)%n]-z[i]),z[i]) for i in range(n)]; return min(arcs)
def stat(idx):
    a=v[idx]; b=np.delete(v,idx); L,z0=near(a,1); return np.abs(np.exp(1j*a).mean()-np.exp(1j*b).mean()),((wr(b-z0)<=L+1e-9).mean() if True else 0),L
s0=stat(np.arange(11)); R=np.array([stat(rng.choice(19,11,replace=False)) for _ in range(20000)]); print('LABEL SWAP: difference of mean directions %.2f, chance %.4f ; share of the new in the shortest arc holding all but one of the old %.2f, chance of an arc as short AND as few new inside: %.4f'%(s0[0],(R[:,0]>=s0[0]-1e-9).mean(),s0[1],((R[:,2]<=s0[2]+1e-9)&(R[:,1]<=s0[1]+1e-9)).mean()))
# (3) cluster plus strays: density f*vonMises(m,k)+(1-f), perihelion only
from scipy.special import i0; fs=np.linspace(0,1,21); ks=np.array([.5,1,1.5,2,3,4,6,8,12.]); mm=D(np.arange(0,360,10.)); dn=np.array([[np.exp(k*np.cos(BC-m))/i0(k) for k in ks] for m in mm]) # m,k,bin
def mix(n,H): h=H.sum(1); Z=dn@h; r=np.exp(ks[None]*np.cos(B[n]['vp']-mm[:,None]))/i0(ks)[None]; return np.log((fs*r[...,None]+1-fs)/(fs*Z[...,None]+1-fs))
for k,h in HN.items():
    lat=0 if 'raw' in k else 1; P=sum(mix(n,HO[lat][n]) for n in OLD); P-=lse(P); L={n:mix(n,h[n]) for n in S9+X3}; b=lambda S: J(np.exp(lse(P+sum(L[n] for n in S)))); Pf=np.exp(P).sum((0,1)); q=np.exp(P+sum(L[n] for n in NEW)); q/=q.sum()
    print('CLUSTER PLUS STRAYS %-13s against: eight %.0f seven %.0f nine %.0f with three %.0f | share in cluster from the old %.2f'%(k,b(NEW),b([n for n in NEW if '35' not in n]),b(S9),b(NEW+X3),(Pf*fs).sum()))
# (4) share of new bodies that may follow the published cluster (perihelion and pole), flat prior
z=np.load('data/b_state.npz'); 
for k,lat in (('raw all',0),('lat all',1),('lat since2016',1)):
    p=np.exp(z['P%d'%lat]).ravel(); q=rng.choice(p.size,3000,p=p/p.sum()); a,c=np.unravel_index(q,(len(TH),len(TH))); f=np.linspace(0,1,101); lf=np.zeros((3000,101))
    for n in NEW:
        H=HN[k][n]; sg=np.sin(B[n]['i'])/S16; A=np.exp(TH[a,1:]*np.cos(BC-TH[a,:1]))/i0(TH[a,1:]); C=np.exp(sg*TH[c,1:]*np.cos(BC-TH[c,:1]))/i0(sg*TH[c,1:]); Zz=np.einsum('ti,ij,tj->t',A,H,C); rl=np.exp(TH[a,1]*np.cos(B[n]['vp']-TH[a,0])+sg*TH[c,1]*np.cos(B[n]['om']-TH[c,0]))/i0(TH[a,1])/i0(sg*TH[c,1]); lf+=np.log((f*rl[:,None]+1-f)/(f*Zz[:,None]+1-f))
    l=np.exp(lf).mean(0); cs=np.cumsum(l)/l.sum(); print('SHARE %-13s best %.2f, below %.2f (95 percent); full cluster %.4f of best'%(k,f[l.argmax()],f[np.searchsorted(cs,.95)],l[-1]/l.max()))
# (5) the published pictures of computed planets
def lut(img,x0,x1,y1,y0): c=img[int(y1):int(y0),int(x0):int(x1)].mean(1); return c,np.linspace(1,0,len(c))
def inv(px,c,v):
    st=max(1,len(c)//240); c=c[::st]; v=v[::st]; a=np.empty(len(px),np.float32); b=a.copy()
    for i in range(0,len(px),20000): d=((px[i:i+20000,None,:].astype(np.float32)-c[None].astype(np.float32))**2).sum(-1); a[i:i+20000]=v[d.argmin(1)]; b[i:i+20000]=np.sqrt(d.min(1))
    return a,b
M={}; I=mi.imread('data/bb21_p5.png')[...,:3]; f=1.45; c,vv=lut(I,1310*f,1326*f,363*f,698*f)
xs=np.arange(int(408*f),int(1232*f)); ys=np.arange(int(215*f),int(847*f)); sub=I[ys[0]:ys[-1]+1,xs[0]:xs[-1]+1]; val,ds=inv(sub[::2,::2].reshape(-1,3),c,vv); bad=(sub[::2,::2,2]>sub[::2,::2,0]+.03)|((sub[::2,::2,1]>sub[::2,::2,0]+.03)); val=np.where(bad|(ds.reshape(bad.shape)>.12),np.nan,val.reshape(bad.shape)); M['Brown Batygin 2021, 5 Me 300 au e0.15 i16']=(100+(xs[::2]/f-405.5)/(1233-405.5)*900,(847.5-ys[::2]/f)/(847.5-213)*360,val)
I=mi.imread('data/sct_p8.png')[...,:3]; c,vv=lut(I,175*f,185*f,216*f,1529*f)
for nm,yt,yb in (('4.1 Me 296 au',213,389),('4.66 Me 319 au',442,617),('2.55 Me 247 au',670,845),('2.36 Me 258 au',898,1073),('3.89 Me 285 au',1126,1302),('5.88 Me 308 au',1354,1530),('3.51 Me 266 au',1582,1758)):
    xs=np.arange(int(241*f),int(764*f)); ys=np.arange(int((yt+2)*f),int((yb-1)*f)); xs=xs[::2]; ys=ys[::2]; sub=I[ys[0]:ys[-1]+1:2,xs[0]:xs[-1]+1:2]; val,ds=inv(sub.reshape(-1,3),c,vv); M['Siraj 2025, '+nm]=(90+(xs/f-239)/(765.5-239)*910,(yb-ys/f)/(yb-yt)*360,val.reshape(sub.shape[:2]))
GP=D(np.arange(0,360,3.)); fine=np.arange(0,360,2.)
def prof(mp,a,fl):
    A,dy,V=mp; w=np.exp(-.5*((A-a)/(.08*a))**2)*np.isfinite(V); col=(np.nan_to_num(V)*w).sum(1)/np.maximum(w.sum(1),1e-9); y=np.interp(fine,dy[::-1],col[::-1],period=360); y=gaussian_filter1d(y,5,mode='wrap'); y/=y.mean(); return (1-fl)*y+fl
def two2(b): 
    o=options(b)[:2,0]; return o
print('--- published pictures; the direction of the planet is learned from the 11 old bodies; stray share 0.1; numbers: against (above 1) the picture compared with random angles')
for nm,mp in M.items():
    r=[]
    for lat,hk in ((1,'lat all'),(1,'lat since2016')):
        lp=np.zeros(len(GP)); 
        def ll(n,H,fl=.1): y=prof(mp,B[n]['a'],fl); h=H.sum(1); at=lambda ang: np.interp(np.degrees(wr(ang)),fine,y,period=360); num=at(B[n]['vp']-GP); den=(at(np.subtract.outer(BC,GP))*h[:,None]).sum(0); return np.log(num/den),num,den
        ev=0
        for n in OLD: lp+=ll(n,HO[lat][n])[0]
        eo=np.exp(lse(lp)-np.log(len(GP))); lp-=lse(lp); ln=sum(ll(n,HN[hk][n])[0] for n in NEW); l3=sum(ll(n,HN[hk][n])[0] for n in NEW+X3); r+= [J(np.exp(lse(lp+ln))),J(np.exp(lse(lp+l3)))]
        if hk=='lat all': pk=np.degrees(GP[lp.argmax()]); fx=J(np.exp(np.interp(254.,np.degrees(GP),ln))); sg={n[2:]:round(float(np.exp(lse(lp+ll(n,HN[hk][n])[0]))),2) for n in NEW}; e0=eo
    co=np.zeros(len(GP)); cn=co.copy()
    for S,t in ((OLD,0),(NEW,1)):
        for n in S: y=prof(mp,B[n]['a'],.1); a2=[np.interp(np.degrees(wr(o-GP)),fine,y,period=360) for o in two2(B[n])]; q=np.log(a2[0]/((a2[0]+a2[1])/2)); (co if t==0 else cn).__iadd__(q)
    # chance under the picture itself of a result as bad as this
    m0=lp.argmax(); H=HN['lat all']; tot=np.zeros(4000); obs=0
    for n in NEW: y=prof(mp,B[n]['a'],.1); h=H[n].sum(1); yb_=np.interp(np.degrees(wr(BC-GP[m0])),fine,y,period=360); pm=h*yb_; Z=pm.sum(); pm/=Z; tot+=np.log(yb_[rng.choice(NBIN,4000,p=pm)]/Z); obs+=np.log(np.interp(np.degrees(wr(B[n]['vp']-GP[m0])),fine,y,period=360)/Z)
    print('%-42s old for it %.1f to 1, planet at %d | new, all finds %.0f (fixed 254: %.0f), since 2016 %.0f, with the three %.0f | place given %.1f | chance under the picture %.4f | singles %s'%(nm,e0,pk,r[0],fx,r[2],r[1],J(np.exp(lse(co-lse(co)+cn))),(tot<=obs).mean(),sg))
# picture for the eye
import matplotlib.pyplot as plt; fig,ax=plt.subplots(1,2,figsize=(11,4))
for a_,k in zip(ax,list(M)[:2]): a_.pcolormesh(M[k][0],M[k][1],M[k][2],cmap='magma',shading='nearest'); [a_.plot(B[n]['a'],(vpd(n)-(254 if 'Brown' in k else 246))%360,m,mec='w',mfc=c) for S,m,c in ((OLD,'o','lime'),(NEW,'s','cyan'),(X3,'^','orange')) for n in S]; a_.set_title(k[:40]); a_.set_xlim(100,1000)
plt.savefig('data/maps.png',dpi=80)
# (6) the three of 2026 in the round-bump tests, and how many bodies decide
for k,lat in (('raw all',0),('lat all',1),('lat since2016',1)): Ls=[L2(B[n],HN[k][n]) for n in NEW+X3]; print('ROUND BUMP %-13s eight %.0f, with the three of 2026 %.0f'%(k,J(bf(z['P%d'%lat],Ls[:8])),J(bf(z['P%d'%lat],Ls))))
C={n:L1(B[n]) for n in NEW+X3}; print('place given: eight %.0f | %.1f, with the three %.0f | %.1f (hypothesis from maps | also place given)'%tuple(J(bf(P_,[C[n] for n in S])) for S in (NEW,NEW+X3) for P_ in (z['P0'],z['c4'])))
p=np.exp(z['P1']).ravel(); q=rng.choice(p.size,500,p=p/p.sum()); a,c=np.unravel_index(q,(len(TH),len(TH))); U={}
for n in NEW: H=HN['lat since2016'][n]; sg=np.sin(B[n]['i'])/S16; A=np.exp(TH[a,1:]*np.cos(BC-TH[a,:1])); Cc=np.exp(sg*TH[c,1:]*np.cos(BC-TH[c,:1])); Zz=np.einsum('ti,ij,tj->t',A,H,Cc); U[n]=(H,sg,A,Cc,Zz)
for N in (8,16,24,32,48,64,96):
    o={}
    for pl in (0,1):
        tt=[]
        for z_ in range(300):
            th=rng.integers(500); l=np.zeros(500)
            for n in (NEW*12)[:N]: H,sg,A,Cc,Zz=U[n]; pm=(H*A[th][:,None]*Cc[th][None] if pl else H).ravel(); j=np.searchsorted(np.cumsum(pm),rng.random()*pm.sum()); i1,i2=divmod(min(j,pm.size-1),NBIN); l+=np.log(A[:,i1]*Cc[:,i2]/Zz)
            tt.append((lse(l)-np.log(500))/np.log(10))
        o[pl]=np.array(tt)
    print('N=%d: no cluster, below 1/10 %.2f below 1/100 %.2f | cluster, above 10 %.2f above 100 %.2f'%(N,(o[0]<-1).mean(),(o[0]<-2).mean(),(o[1]>1).mean(),(o[1]>2).mean()),flush=True)
print('sec %.0f'%(time.time()-t0))
