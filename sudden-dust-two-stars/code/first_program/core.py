"""qv-collide: every star of AllWISE that looks like a bare star in 2010, its NEOWISE half-year medians 2014-2024, and a loose screen for a dust burst.
Reads only 10 of 143 columns of IRSA's public parquet copy of the NEOWISE single-exposure table (bucket nasa-irsa-wise, no login)."""
import numpy as np, time, os, sys
try: import pyarrow.parquet as pq, pyarrow.fs as pf, pyarrow.compute as pc
except ImportError: pass
B='nasa-irsa-wise/wise/neowiser/catalogs/p1bs_psd/healpix_k5/'; PARTS=[f'year{i}' for i in range(1,12)]+['addendum']
COL=['allwise_cntr','w1mpro','w2mpro','w1mpro_allwise','w2mpro_allwise','j_m_2mass','k_m_2mass','cc_flags','qual_frame','mjd']
F1,F2=309.54,171.787; NE=23; T0=56630.0; H=182.62; _fs=None
def fs():
    global _fs
    if _fs is None: _fs=pf.S3FileSystem(anonymous=True,region='us-west-2',request_timeout=60,connect_timeout=20,retry_strategy=pf.AwsStandardS3RetryStrategy(max_attempts=6))
    return _fs
def filelist():
    """{pixel:[paths]} from IRSA's own row-count files"""
    D={}
    for y in PARTS:
        t=fs().open_input_stream(B+y+'/row-counts-per-file.csv').read().decode().split('\n')[1:]
        for l in t:
            if l: p,n=l.rsplit(',',1); D.setdefault(int(p.split('healpix_k5=')[1].split('/')[0]),[]).append((B+y+'/'+p,int(n)))
    return D
def rows(path):
    t=pq.ParquetFile(fs().open_input_file(path),pre_buffer=True).read(columns=COL,use_threads=False); g=lambda c:t.column(c)
    nn=pc.is_valid(g('allwise_cntr')).to_numpy(); f=lambda c:g(c).to_numpy(zero_copy_only=False).astype('f4')
    a1,a2,j,k=f('w1mpro_allwise'),f('w2mpro_allwise'),f('j_m_2mass'),f('k_m_2mass')
    with np.errstate(invalid='ignore'): m=nn&(a1>6.5)&(a1<15.6)&(a2<15.5)&(np.abs(a1-a2)<0.35)&(j-k<1.35)&(j-k>-0.2)
    m&=pc.fill_null(pc.greater(g('qual_frame'),0),False).to_numpy(zero_copy_only=False)
    i=np.where(m)[0]; cc=g('cc_flags').take(i).to_numpy(zero_copy_only=False).astype('U4') if len(i) else np.array([],'U4')
    u,v=np.unique(cc,return_inverse=True); up=np.array([any(ch in 'DPHO' for ch in x[:2]) for x in u],bool); up=up[v] if len(u) else np.zeros(0,bool)
    c=pc.fill_null(g('allwise_cntr'),0).take(i).to_numpy(zero_copy_only=False).astype('i8')
    return c,f('w1mpro')[i],f('w2mpro')[i],a1[i],a2[i],j[i],k[i],g('mjd').to_numpy(zero_copy_only=False).astype('f8')[i],up
def med(key,w,ng):
    """median, error and count of w in groups key (0..ng-1)"""
    ok=np.isfinite(w); key,w=key[ok],w[ok]; s=np.sort(key.astype('f8')*100+w); g=(s//100).astype('i8'); x=(s-g*100.0)
    n=np.bincount(g,minlength=ng); a=np.r_[0,np.cumsum(n)[:-1]]; M=np.full(ng,np.nan,'f4'); E=M.copy(); q=n>=3; at=lambda f: x[(a[q]+np.clip((n[q]*f),0,n[q]-1).astype('i8'))]
    hi=a[q]+n[q]//2; lo=a[q]+(n[q]-1)//2; M[q]=.5*(x[hi]+x[lo]); E[q]=1.253*np.maximum((at(.75)-at(.25))/1.35,.01)/np.sqrt(n[q]); return M,E,n
def tables(P):
    """P = output of rows() joined. -> dict of arrays per source"""
    c,w1,w2,a1,a2,j,k,t,up=P; u,first,inv=np.unique(c,return_index=True,return_inverse=True); ns=len(u)
    ph=((t-T0)%H)/H; h=np.bincount((ph*40).astype(int),minlength=40).astype(float); h3=h+np.roll(h,1)+np.roll(h,-1); cut=(np.argmin(h3)+.5)/40   # emptiest phase = border of a half-year
    e=np.floor((t-T0)/H-cut).astype(int)+1; e=np.clip(e,0,NE-1); key=inv.astype('i8')*NE+e
    M1,E1,N1=med(key,w1,ns*NE); M2,E2,N2=med(key,w2,ns*NE); R=lambda x:x.reshape(ns,NE)
    T=np.array([np.median(t[e==q]) if (e==q).any() else np.nan for q in range(NE)]); M1,E1,M2,E2,N1,N2=map(R,(M1,E1,M2,E2,N1,N2))
    U=np.bincount(inv,weights=up,minlength=ns)/np.bincount(inv,minlength=ns); Z=[]
    for M,a in ((M1,a1[first]),(M2,a2[first])):   # half-year zero points from the bright constant stars of the pixel, tied to AllWISE
        b=(a>8.5)&(a<13.3)&(np.isfinite(M).sum(1)>=6)
        if b.sum()>40:
            z=np.nanmedian(M[b]-a[b][:,None],axis=0); M-=np.where(np.isfinite(z),z,0); Z.append(z)
    return dict(cntr=u,a1=a1[first],a2=a2[first],j=j[first],k=k[first],M1=M1,E1=E1,M2=M2,E2=E2,N1=N1,N2=N2,T=T,U=U.astype('f4'),Z=Z)
def ratio(b1,b2,m1,m2):
    """extra light 4.6 over 3.4 micron (Jy/Jy)"""
    return F2*(10**(-.4*m2)-10**(-.4*b2))/(F1*(10**(-.4*m1)-10**(-.4*b1)))
def screen(D,fl=.012):
    """loose screen; returns index, class (1 = rise seen after a quiet time, 2 = already up in 2014 against 2010 and fading), onset epoch, numbers"""
    M1=np.concatenate([D['a1'][:,None],D['M1']],1); M2=np.concatenate([D['a2'][:,None],D['M2']],1)
    E1=np.hypot(np.concatenate([np.full((len(M1),1),.035,'f4'),D['E1']],1),fl); E2=np.hypot(np.concatenate([np.full((len(M2),1),.035,'f4'),D['E2']],1),fl); n=M2.shape[1]
    s=np.sort(np.where(np.isfinite(M2),M2,-9),1); fa=s[:,-3]   # third faintest half-year
    G=np.where(np.isfinite(M2),M2,99); pk=np.min(np.maximum(G[:,1:],np.roll(G,-1,1)[:,1:])[:,:-1],1); me=np.nanmedian(np.concatenate([D['E2'],np.full((len(M2),1),np.nan,'f4')],1),1); w=np.where((fa-pk>np.maximum(.06,3.4*me))&(np.isfinite(M2).sum(1)>=6))[0]; out=[]
    with np.errstate(all='ignore'):
        for i in w:
            v=np.where(np.isfinite(M2[i])&np.isfinite(M1[i]))[0]; m1,m2,e1,e2=M1[i][v],M2[i][v],E1[i][v],E2[i][v]
            if len(v)<6: continue
            best=None
            for q in range(3,len(v)-1):
                b2=np.median(m2[:q]); b1=np.median(m1[:q]); r2=max(1.48*np.median(np.abs(m2[:q]-b2)),np.median(e2[:q])/1.5); r1=max(1.48*np.median(np.abs(m1[:q]-b1)),np.median(e1[:q])/1.5)
                d2=b2-m2[q:]; s2=d2/np.hypot(e2[q:],r2/np.sqrt(q)*1.25); d1=b1-m1[q:]; s1=d1/np.hypot(e1[q:],r1/np.sqrt(q)*1.25)
                a=float(np.hypot(s2[0],s2[1]))
                if a>7 and min(s2[0],s2[1])>3 and min(d2[0],d2[1])>.05 and np.max(b2-m2[:q])<.5*max(d2[:3]) and (best is None or a>best[0]): 
                    p=int(np.argmax(d2)); best=(a,1,int(v[q]),d1[p],d2[p],s1[p],s2[p],ratio(b1,b2,m1[q+p],m2[q+p]),b1,b2,r1,r2,d2[-3:].mean())
            if best is None:
                d2=m2[0]-m2[1:]; d1=m1[0]-m1[1:]; s2=d2/e2[1:]; e=np.median(d2[-4:])
                dr=np.median(m2[-4:])-m2[1:3]; ed=np.hypot(e2[1:3],np.median(e2[-4:])/1.6)
                if d2[0]>.15 and d2[1]>.12 and min(s2[0],s2[1])>5 and e<.6*d2[0] and min(dr)>.07 and min(dr/ed)>4: best=(min(s2[0],s2[1]),2,1,d1[0],d2[0],d1[0]/e1[1],s2[0],ratio(m1[0],m2[0],m1[1],m2[1]),m1[0],m2[0],0,0,e)
            if best is not None and np.isfinite(best[7]) and (best[7]>.6 or best[7]<0): out.append((i,)+best)
    return out
def pixel(files,deadline=1e18):
    L=[]; nr=0
    for p,n in files:
        for a in range(4):
            try: L.append(rows(p)); nr+=n; break
            except Exception as ex:
                if a==3: raise
                time.sleep(3*(a+1))
    P=[np.concatenate(x) for x in zip(*L)]; del L
    if len(P[0])<100: return None,[],nr
    D=tables(P); return D,screen(D),nr
