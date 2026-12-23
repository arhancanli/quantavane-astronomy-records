"""Gaia DR4 epoch photometry (G) from the bulk mirror by page reads; counts only. Needs pyarrow."""
import sys,os,json,time,numpy as np
H='./'; sys.path.insert(0,H+'code'); import bhp_pages as P
D=H+'data/lc/'; os.makedirs(D,exist_ok=True); net=P.Net(); f=H+'data/ep_listing.txt'
if not os.path.exists(f): open(f,'w').write(net.get(P.ROOT+'Photometry/EpochPhotometry/_data_file_sizes.txt').decode())
T=P.Table(net,listing=open(f).read()); ids=[x for x in open(sys.argv[1]).read().split() if not os.path.exists(D+x+'.json')]; n=b=0; t0=time.time()
for i in sorted(ids,key=int):
    if net.b>6.5e8: print('stop: 650 MB reached'); break
    try:
        r=T.read(T.locate(int(i)),P.GC); t,fl,e=(np.asarray(r[c],float) for c in P.GC); k=np.isfinite(t)&np.isfinite(fl)&np.isfinite(e)&(e>0); assert k.sum()>0
        json.dump(dict(G=[t[k].tolist(),fl[k].tolist(),e[k].tolist()]),open(D+i+'.json','w')); n+=1
    except Exception as x: b+=1; print(i,repr(x)[:120],flush=True)
    if (n+b)%25==0: print(n,b,'%.0f s %.0f MB'%(time.time()-t0,net.b/1e6),flush=True)
print('RESULT gaia saved',n,'failed',b,'%.0f s %.0f MB'%(time.time()-t0,net.b/1e6))
