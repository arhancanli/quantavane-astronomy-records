"""position of the pulse: the paper's rule and fit (paper/pixcheck.py star(), gfit(), order()), pixels from the public bucket (TESS-SPOC pixel files, else cut-outs of the full-frame cubes). files are measured in memory, nothing is kept.
usage: list file with ids, best first; MB limit"""
from hbx import *; import io,warnings; warnings.filterwarnings('ignore'); from astropy.io import fits; from astropy.wcs import WCS
from scipy.optimize import least_squares
src=open(H0+'paper/pixcheck.py').read(); ns=dict(np=np,least_squares=least_squares,T=T,H=F2.rstrip('/')); exec(src[src.index('def gfit('):src.index('def motion(')],ns); exec(src[src.index('def order('):src.index("if __name__")],ns); gfit,order=ns['gfit'],ns['order']
MAXMB=float(sys.argv[2]) if len(sys.argv)>2 else 900
bd=open(os.path.expanduser('./common/bdhunt_s5_pix.py')).read(); sys.path[:0]=[os.path.expanduser('./common')]; import tess_stars2px as TP; g2=dict(np=np,fits=fits,WCS=WCS,io=io,get=lambda k,rng=None,n=4: s3(k,rng,n)); exec(bd[bd.index('def hdr('):bd.index('def gfit(')],g2); cube=g2['cube']; sc=[None]
def tpf(tic,s):
    t='%016d'%int(tic); p='/'.join((t[:4],t[4:8],t[8:12],t[12:])); d=s3(f'mast/hlsp/tess-spoc/s{s:04d}/target/{p}/hlsp_tess-spoc_tess_phot_{t}-s{s:04d}_tess_v1_tp.fits')
    if not d: return None
    with fits.open(io.BytesIO(d),memmap=False) as h:
        x=h[1].data; hd=h[1].header; w=WCS(naxis=2); w.wcs.crpix=[hd['1CRPX5'],hd['2CRPX5']]; w.wcs.crval=[hd['1CRVL5'],hd['2CRVL5']]; w.wcs.ctype=[hd['1CTYP5'],hd['2CTYP5']]; w.wcs.cdelt=[hd['1CDLT5'],hd['2CDLT5']]; w.wcs.pc=[[hd['11PC5'],hd['12PC5']],[hd['21PC5'],hd['22PC5']]]; fl=np.array(x['FLUX'],'f4'); fb=np.array(x['FLUX_BKG'],'f4') if 'FLUX_BKG' in x.names else 0; return np.array(x['TIME'],float),fl+fb,np.array(x['QUALITY']),w,'tpf',[np.array(x[c],float) for c in('POS_CORR1','POS_CORR2')]
def star(r,v,q,sec,point):
    z=np.load(f"{F2}data/lc/{r['id']}.npz"); y=z[v['nm']].astype(float); F=T.Fit(z['t'],y,z['sec'],r['e'],r['w']); f,c,x,mod,res=F.f(v['P'],v['T0'],True); tide=np.array(F.B).T@c; ra,de=float(q['ra']),float(q['dec']); D=tpf(r['tic'],sec)
    if D is None:
        o_=TP.tess_stars2px_function_entry(1,ra,de,scInfo=sc[0]); sc[0]=o_[8]; h=[(int(b),int(c_),float(d),float(e)) for a,b,c_,d,e in zip(*o_[3:8]) if int(a)==sec]
        if not h: raise RuntimeError('no pixels')
        D=cube(ra,de,sec,*h[0]); 
        if D is None: raise RuntimeError('no cube')
        D=(*D[:5],None)
    t,X,Qf,wc,kind,mot=D; px,py=[float(a) for a in wc.all_world2pix(np.array([[ra,de]]),0)[0]]; ny,nx=X.shape[1:]; cx,cy=int(round(px)),int(round(py)); out=np.zeros((len(t),11,11),'f4')
    for a in range(11):
        for b in range(11):
            Y_,X_=cy-5+a,cx-5+b
            if 0<=Y_<ny and 0<=X_<nx: out[:,a,b]=X[:,Y_,X_]
    X=out; px,py=px-cx+5,py-cy+5; g=np.isfinite(t)&((Qf&0b1011111111111)==0)&(np.nansum(X,(1,2))>0); t,X=t[g],np.nan_to_num(X[g]); live=np.median(X,0).ravel()!=0
    k=np.r_[0,np.nonzero(np.diff(np.floor(t*24)))[0]+1]; m=np.diff(np.r_[k,len(t)]); mt=[np.nan_to_num(a[g]) for a in mot] if mot is not None else None; t=np.add.reduceat(t,k)/m; X=np.add.reduceat(X,k,axis=0)/m[:,None,None]; mt=[np.add.reduceat(a,k)/m for a in mt] if mt is not None else None
    ph=((t-v['T0'])/v['P']+.5)%1-.5; mm=np.interp(ph,F.ph,tide); mm-=np.median(mm); pp=np.ptp(np.interp(np.linspace(-.5,.5,2000),F.ph,tide)); n=len(t); f=X.reshape(n,-1); lv=f[:,live]; bg=np.median(np.sort(lv,1)[:,:max(5,int(.2*lv.shape[1]))],1); f=np.where(live,f-bg[:,None],0); I=np.median(f,0); cut=np.r_[0,np.nonzero(np.diff(t)>.6)[0]+1,n]; B=[mm]; ok=np.zeros(n,bool)
    for a,b in zip(cut[:-1],cut[1:]):
        if t[b-1]-t[a]<2.5: continue
        ok[a:b]=(t[a:b]>t[a]+.15)&(t[a:b]<t[b-1]-.1); u=np.linspace(-1,1,b-a)
        for p in range(4): e=np.zeros(n); e[a:b]=u**p; B.append(e)
    if point:
        if mt is None: raise RuntimeError('no motion')
        B+=[a-np.mean(a) for a in mt]
    B=np.array(B).T; B=B/np.r_[1,np.abs(B[:,1:]).max(0)+1e-12]; w=ok.astype(float)
    for _ in range(4): c,*_=np.linalg.lstsq(B*w[:,None],f*w[:,None],rcond=None); e=np.abs(f-B@c).max(1); w=ok*(e<6*np.median(e[ok])).astype(float)
    rs=(f-B@c)[w>0]; s1=np.sqrt(np.linalg.pinv((B*w[:,None]).T@(B*w[:,None]))[0,0])*rs.std(0)*2.; A_,E=(c[0]*pp).reshape(11,11),(s1*pp).reshape(11,11); E=np.where(live.reshape(11,11),E,1e9); I=I.reshape(11,11); qa,ea=gfit(A_,E,px,py); qi,ei=gfit(I,np.where(live.reshape(11,11),np.maximum(np.sqrt(np.abs(I)),I.max()*.01),1e9),px,py); s=21.; er=float(np.hypot(ea[1],ea[2])/np.sqrt(2)*s)
    return dict(id=r['id'],sec=int(sec),kind=kind,point=point,snr=round(float(qa[0]/ea[0]),1),d=round(float(np.hypot(qa[1]-px,qa[2]-py)*s),1),dimg=round(float(np.hypot(qa[1]-qi[1],qa[2]-qi[2])*s),1),dstar=round(float(np.hypot(qi[1]-px,qi[2]-py)*s),1),err=round(er,1),sig=round(float(qa[3]),2),n=int(w.sum()),live=int(live.sum()))
PDJ=json.load(open(F2+'out/products.json'))
def pick(i,r,o):
    # sectors that have a TESS-SPOC pixel file, those of the light curve first, short files first; a full-frame cut-out only when a star has none
    tp={int(k) for k,x in (PDJ.get(i) or ['',{}])[1].items() if 'TESS-SPOC' in x}|{int(x[:-1]) for x in r['prov'].split() if x.endswith('T')}; a=[s for s in o if s in tp]; b=sorted(s for s in tp if s not in o); c=[s for s in a if s<56]+[s for s in b if s<56]+[s for s in a if s>=56]+[s for s in b if s>=56]
    return (c or o[:1])[:3]
def pos(L):
    c=[(q['d'],np.hypot(q['err'],4.)) for q in L if q['snr']>=3 and q['err']<=12]
    if not c: return 'UNCLEAR'
    off=[d-21>2*s for d,s in c]; return 'ON' if any(d<=21 for d,s in c) and not any(off) else 'OFF' if all(off) else 'UNCLEAR'
if __name__=='__main__':
    ids=open(sys.argv[1]).read().split(); fo=F2+'out/pixels.jsonl'; have={}
    for l in (open(fo) if os.path.exists(fo) else []): a=json.loads(l); have.setdefault(a['id'],[]).append(a)
    SRC={}
    for f in ('results/new.jsonl','results/full/results.jsonl'): SRC.update({(r:=json.loads(l))['id']:r for l in open(H0+f)})
    print('START pix',len(ids),time.ctime(),flush=True); t0=time.time(); st={}
    for i in ids:
        r=SRC[i]; v=S.verdict(r); q=Q[i]; L=have.setdefault(i,[]); o=order(v,r,3); o=pick(i,r,o); tried={(a['sec'],a['point']) for a in L}
        for sec,pt in [(s,False) for s in o[:2]]+[(s,True) for s in o]:
            c=pos(L)
            if c=='ON' or NET['b']/1e6>MAXMB: break
            if (sec,pt) in tried: continue
            if pt and pos([a for a in L if a['point']])=='ON': break
            try: a=star(r,v,q,sec,pt)
            except Exception as x: print('FAIL',i,sec,pt,repr(x)[:90],flush=True); a=dict(id=i,sec=int(sec),point=pt,snr=0,d=99,err=99,fail=repr(x)[:60])
            L.append(a); open(fo,'a').write(json.dumps(a)+'\n')
        P1=[a for a in L if not a['point']]; P2=[a for a in L if a['point']]; c=pos(P1); c='ON' if c=='ON' or pos(P2)=='ON' else c; st[i]=c; print(i,c,[(a['sec'],a['d'],a['err'],a['snr'],a.get('kind')) for a in L],round(NET['b']/1e6),'MB',round(time.time()-t0),flush=True)
        if NET['b']/1e6>MAXMB: print('MB LIMIT'); break
    import collections; print('RESULT pix',len(st),collections.Counter(st.values()),round(NET['b']/1e6),'MB',time.ctime(),flush=True)
