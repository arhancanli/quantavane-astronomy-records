"""Fetch only what the test needs from the public bucket stpubdata: TESS rows within 3 d of each predicted transit (2-min SPOC, else TESS-SPOC full-frame), whole Kepler long-cadence quarters with a transit. -> data/lc/<id>.npz ; log one line per planet. Resumable. usage: rings_get.py tess|kepler|ids"""
import pandas as pd,numpy as np,json,urllib.request,urllib.parse,time,os,sys,io,re
from astropy.io import fits
B='https://stpubdata.s3.amazonaws.com/'; NB=[0]; os.makedirs('data/lc',exist_ok=True)
def get(u,rng=None,n=4):
    for k in range(n):
        try:
            h={'User-Agent':'python-client'}; 
            if rng: h['Range']='bytes=%d-%d'%rng
            r=urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=60).read(); NB[0]+=len(r); return r
        except urllib.error.HTTPError as x:
            if x.code in (404,416): return b''
            err=x; time.sleep(3*(k+1))
        except Exception as x: err=x; time.sleep(3*(k+1))
    raise err
def ls(p): return re.findall(r'<Key>([^<]+)</Key>',get(B+'?'+urllib.parse.urlencode({'list-type':2,'prefix':p})).decode())
FM={'D':'>f8','E':'>f4','J':'>i4','K':'>i8','I':'>i2'}
def rows(key,wins):
    """rows of the light-curve table inside the time windows"""
    raw=get(B+key,(0,40319)); 
    def hd(o):
        s=''; 
        while True:
            blk=raw[o:o+2880].decode('latin1'); s+=blk; o+=2880
            if re.search(r'(^|.{80})*END {77}$',blk) or 'END'+' '*77 in blk: return fits.Header.fromstring(s),o
            if o>len(raw): raise ValueError('header too long')
    _,o=hd(0); h,o=hd(o); nr,w=h['NAXIS2'],h['NAXIS1']; dt=[]
    for i in range(1,h['TFIELDS']+1):
        m=re.match(r'(\d*)([A-Z])',h['TFORM%d'%i]); dt.append((h['TTYPE%d'%i],FM[m[2]]) if m[1] in ('','1') else (h['TTYPE%d'%i],FM[m[2]],(int(m[1]),)))
    dt=np.dtype(dt); assert dt.itemsize==w; t0,t1=h['TSTART'],h['TSTOP']; cad=(t1-t0)/nr; out=[]
    for a,b in wins:
        i,j=int(max(0,(a-t0)/cad-30)),int(min(nr,(b-t0)/cad+30))
        if j-i<50: continue
        d=get(B+key,(o+i*w,o+j*w-1)); d=np.frombuffer(d[:len(d)//w*w],dt); f='PDCSAP_FLUX'; q=d['QUALITY']; g=np.isfinite(d['TIME'])&np.isfinite(d[f])&((q&0b0001010101111111&~64)==0)
        out.append((d['TIME'][g].astype(float),(d[f][g]/np.nanmedian(d[f][g])).astype(float),float(np.nanmedian(d['SAP_BKG'][g]/d[f][g])) if 'SAP_BKG' in dt.names and g.any() else 0.))
    return out,cad
fp=json.load(open('data/footprints.json')); KR=[k for k in fp if 'region' in k][0]
SEC=np.array([int(o.split('-')[1][1:]) for o in fp['obs_id']]); TM=np.array(fp['t_min'],float),np.array(fp['t_max'],float)
POLY=[]
for s in fp[KR]:
    v=np.array(re.findall(r'-?\d+\.?\d*(?:[eE][-+]?\d+)?',s),float).reshape(-1,2); r,d=np.radians(v.T); POLY.append(np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)])
def inside(ra,de):
    r,d=np.radians([ra,de]); p=np.array([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]); o=[]
    for i,V in enumerate(POLY):
        if V.mean(0)@p<.9: continue
        c=[np.cross(V[j],V[(j+1)%len(V)])@p for j in range(len(V))]
        if min(c)>-2e-4 or max(c)<2e-4: o.append(i)
    return o
def tess(r):
    T=r.T0-2457000.; P=r.pl_orbper; X=[]; info=[]; I=inside(r.ra,r.dec); tic='%016d'%int(r.tic); td='/'.join(tic[i:i+4] for i in range(0,16,4)); secs=[]
    for i in I:
        a,b=TM[0][i]-56999.5,TM[1][i]-56999.5; n=np.arange(np.ceil((a-T-.2)/P),np.floor((b-T+.2)/P)+1); tt=T+n*P
        if len(tt): secs.append((SEC[i],tt,a,b))
    if r.kind=='hot': secs=secs[-4:]
    for s,tt,a,b in secs[-26:]:
        ks=[k for k in ls('tess/public/tid/s%04d/%s/'%(s,td)) if k.endswith('s_lc.fits')]; src='SPOC'
        if not ks: ks=[k for k in ls('mast/hlsp/tess-spoc/s%04d/target/%s/'%(s,td)) if k.endswith('_lc.fits')]; src='FFI'
        if not ks: info.append((int(s),'none')); continue
        w=3.2 if r.kind=='cool' else 40; W=[]
        for t in tt:
            if W and t-w<W[-1][1]: W[-1][1]=t+w
            else: W.append([t-w,t+w])
        try: O,cad=rows(ks[0],W)
        except Exception as x: info.append((int(s),repr(x)[:50])); continue
        for t,f,bg in O: X.append((t,f,np.full(len(t),s,np.int16),np.full(len(t),cad*1440,np.float32)))
        info.append((int(s),src,round(cad*1440,2)))
    return X,info
def kepler(r):
    kk='%09d'%int(r.kic); X=[]; info=[]
    for k in ls(f'kepler/public/lightcurves/{kk[:4]}/{kk}/'):
        if not k.endswith('_llc.fits'): continue
        with fits.open(io.BytesIO(get(B+k)),memmap=False) as h: d=h[1].data; q=h[0].header['QUARTER']; t=np.array(d['TIME'],float); f=np.array(d['PDCSAP_FLUX'],float); g=np.isfinite(t)&np.isfinite(f)&((np.array(d['SAP_QUALITY'])&0b1111111101111)==0)
        t,f=t[g],f[g]
        if len(t)<100: continue
        T=r.T0-2454833.; n=np.round((t-T)/r.pl_orbper); near=np.abs(t-T-n*r.pl_orbper)<4
        if near.sum()<20: continue
        X.append((t[near],f[near]/np.median(f),np.full(near.sum(),q,np.int16),np.full(near.sum(),29.424,np.float32))); info.append(int(q))
    return X,info
if __name__=='__main__':
    S=pd.read_csv('data/targets.csv'); m=sys.argv[1]; S=S[S.src==m] if m in('tess','kepler') else S[S.id.isin(sys.argv[1:])]
    for r in S.itertuples():
        f=f'data/lc/{r.id}.npz'
        if os.path.exists(f): continue
        t0=time.time()
        try: X,info=(tess if r.src=='tess' else kepler)(r)
        except Exception as x: print('ERR',r.id,repr(x)[:100],flush=True); continue
        if X: np.savez_compressed(f,t=np.concatenate([x[0] for x in X]),f=np.concatenate([x[1] for x in X]).astype(np.float32),s=np.concatenate([x[2] for x in X]),c=np.concatenate([x[3] for x in X]))
        print(r.id,r.src,'got' if X else 'EMPTY',len(X),info if r.src=='kepler' else ' '.join(f'{a[0]}{a[1][0]}' for a in info),'%.0fs %.0fMB'%(time.time()-t0,NB[0]/1e6),flush=True)
        if NB[0]>9e8: print('STOP download limit',flush=True); break
    print('RESULT done',m,flush=True)
