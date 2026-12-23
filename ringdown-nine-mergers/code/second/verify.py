# compares the strain on disk with my own reads of the public files (same GPS slice, sample by sample) and prints the data-quality bits
import sys,json,numpy as np,h5py,os,hashlib
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0,R+'/code')
import osdf
for l in open(R+'/data/fetch2.txt').read().split()+open(R+'/data/fetchlist.txt').read().split():
    n,g,i=l.split(',')
    if n not in sys.argv[1:]: continue
    try:
        z=np.load(f'{R}/data/strain/{n}_{i}.npz'); p,s=osdf.path(float(g),i); f=osdf.RF(osdf.BASE+p); h=h5py.File(f,'r'); d=h['strain/Strain']; fs=d.shape[0]//4096; a=int(round((float(z['t0'])-s)*fs)); x=d[a:a+len(z['x'])]; q=h['quality/simple/DQmask'][a//fs:(a+len(x))//fs]; nm=[k.decode() for k in h['quality/simple/DQShortnames'][:]]; inj=h['quality/injections/Injmask'][a//fs:(a+len(x))//fs]
        off=[nm[k] for k in range(len(nm)) if ((q>>k)&1).min()==0]; e=int(float(g)-float(z['t0'])); off0=[nm[k] for k in range(len(nm)) if ((q[e-2:e+3]>>k)&1).min()==0]
        print(n,i,'same' if np.array_equal(np.nan_to_num(x),np.nan_to_num(z['x'])) else 'DIFFERENT',f'{f.n/1e6:.0f} MB sha',hashlib.sha256(np.ascontiguousarray(x,dtype=np.float64).tobytes()).hexdigest()[:12],'nan',int(np.isnan(x).sum()),'bits off anywhere',off,'at event',off0,'injbits',np.unique(inj).tolist()[:4],flush=True)
    except Exception as E: print(n,i,'FAIL',repr(E)[:150],flush=True)
