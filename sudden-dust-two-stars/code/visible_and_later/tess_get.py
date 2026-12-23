"""TESS full frame images: 41 rows around a star, by range request from the operator's public bucket stpubdata (one request at a time)."""
import sys,os,re,json,time,urllib.request,urllib.parse,numpy as np
sys.path.insert(0,'scratch/rel/pylib')
from tess_stars2px import tess_stars2px_function_entry as t2p
B='https://stpubdata.s3.us-east-1.amazonaws.com/'; T=dict(J195819=(299.581639,37.852756),J085453=(133.721052,-41.442956)); tot=0
def g(u,rng=None,to=60):
    global tot
    h={'User-Agent':'python-client'}; 
    if rng: h['Range']='bytes=%d-%d'%rng
    for k in range(3):
        try: b=urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=to).read(); tot+=len(b); return b
        except Exception as e:
            er=e; time.sleep(2)
    raise er
def ls(prefix,after=None,n=1000,delim=None):
    q={'list-type':2,'prefix':prefix,'max-keys':n}; 
    if after: q['start-after']=after
    if delim: q['delimiter']=delim
    x=g(B+'?'+urllib.parse.urlencode(q)).decode(); return re.findall(r'<Key>(.*?)</Key>',x),re.findall(r'<CommonPrefixes><Prefix>(.*?)</Prefix>',x)
def hdr(b,o):
    H={}; 
    while True:
        for i in range(36):
            c=b[o+80*i:o+80*i+80].decode('ascii','replace')
            if c.startswith('END '): return H,o+2880
            if c[8:10]=='= ':
                v=c[10:].split('/')[0].strip(); H[c[:8].strip()]=v.strip("' ")
        o+=2880
NF=int(sys.argv[1]) if len(sys.argv)>1 else 12
for n,(ra,de) in T.items():
    r=t2p(0,ra,de); print(n,'tess-point sectors',list(zip(r[3],r[4],r[5],np.round(r[6]),np.round(r[7]))),flush=True)
    for s,cam,ccd,cx,cy in zip(r[3],r[4],r[5],r[6],r[7]):
        f=f'ffi/{n}_s{s:03d}.npz'
        if os.path.exists(f): continue
        try:
            y=ls(f'tess/public/ffi/s{s:04d}/',delim='/')[1]
            if not y: print('  s',s,'not in the bucket'); continue
            days=[d for yy in y for d in ls(yy,delim='/')[1]]
            pick=[days[int(i)] for i in np.unique(np.linspace(1,len(days)-2,NF).round())]; I=[];M=[]
            for d in pick:
                p=f'{d}{cam}-{ccd}/'; yr,dd=d.split('/')[-3:-1]; k,_=ls(p,after=f'{p}tess{yr}{dd}115959',n=3); k=[x for x in k if x.endswith('ffic.fits')]
                if not k: continue
                b=g(B+k[0],(0,2880*20-1)); H0,o=hdr(b,0); H,o=hdr(b,o); nx=int(H['NAXIS1']); r0=int(cy)-1-22; 
                if H.get('XTENSION')!='IMAGE' or H['BITPIX']!='-32': print('format',H.get('XTENSION'),H.get('BITPIX')); continue
                a=np.frombuffer(g(B+k[0],(o+r0*nx*4,o+(r0+45)*nx*4-1)),'>f4').reshape(45,nx); c0=int(cx)-1-22; I.append(a[:,c0:c0+45].astype('f4'))
                M.append(dict(file=k[0].split('/')[-1],r0=r0,c0=c0,q=H.get('DQUALITY'),t=float(H['TSTART']),wcs={q:H[q] for q in H if re.match(r'(CRPIX|CRVAL|CD\d|CTYPE|A_|B_|CUNIT|RADESYS)',q) and q[-4:]!='DMAX'}))
            np.savez(f,I=np.array(I),M=json.dumps(M)); print('  s',s,f'{cam}-{ccd}','frames',len(I),'median of the middle pixel %.0f'%np.median([i[22,22] for i in I]),'%.0f MB so far'%(tot/1e6),flush=True)
        except Exception as e: print('  s',s,'ERR',repr(e)[:150],flush=True)
print('RESULT ffi_get end %.1f MB'%(tot/1e6),time.ctime(),flush=True)
