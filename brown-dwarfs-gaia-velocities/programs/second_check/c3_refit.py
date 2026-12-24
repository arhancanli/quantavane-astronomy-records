import sys; sys.path.insert(0,'.')
from c3_lib import *
import time; t00=time.time(); vis,el,R,T=load(); FN='refit.json'; out=json.load(open(FN)) if os.path.exists(FN) else {}
for j,r in enumerate(R):
    if r['set']+r['gaia_dr4'] in out or time.time()-t00>float(sys.argv[1]): continue
    k=(r['set'],r['gaia_dr4']); t=T[k]; v,jd,e,V=good(vis,t['ap']); n=len(V); s=Star(el[(t['sid'],t['st'])],jd,V,e); rng=np.random.default_rng(5); o=dict(sid=t['sid'],ap=t['ap'],st=t['st'],verdict=r['result_first_run'],n=n,ep=epochs(jd),P=t['P'],D=t['D'],sig=t['sig'],logg=t['logg'],G=t['G'],M1=t['M1'],fl=t['f'],sfl=t['sf'],pbl=t['pbest'],p1l=t['p1'])
    o['nc2']=sum(F(q['ncomp'])>1 and F(q['snr'])>20 for q in v); o['snr']=float(np.median([F(q['snr']) for q in v])); o['flag']=sum(F(q['flag'])!=0 for q in v); o['e_med']=float(np.median(e))
    c0=((V-(V@s.w)/s.w.sum())**2)@s.w; o['c0']=c0; o['rms']=float(np.std(V)); o['K']=float(np.ptp(rv(s.mu,jd)[0])); o['ptp']=float(np.ptp(V)); best=None
    for sg in(1,-1):
        st,qm=s.starts(sg,rng); c,y=s.fixed(sg,st); cf=s.free(sg,[(y,1.),(st[1],1.)]+[(np.zeros(s.d),f0) for f0 in(.3,2.,5.,12.)])
        if best is None or c<best[0]: best=(c,y,sg,qm)
        if 'cf' not in o or cf[0]<o['cf']: o.update(cf=cf[0],ff=cf[1],sff=cf[2],yf=float((cf[3]**2).sum()))
    c,y,sg,qm=best; o.update(c1=c,yy=float((y**2).sum()),sg=sg,qdraw=qm,x=list(map(float,s.mu+s.L@y)),p1=float(X2.sf(c,n-1)),p0=float(X2.sf(c0,n-1)),pf=float(X2.sf(o['cf'],max(n-2,1))))
    if n>=4 and o['p1']<1e-3:   # one bad visit left out: does the dark orbit fit then?
        w=[]
        for i in range(n):
            h=np.arange(n)!=i; z=Star(el[(t['sid'],t['st'])],jd[h],V[h],e[h]); ci,_=z.fixed(sg,[y]); w.append((ci,i))
        ci,i=min(w); o.update(cdrop=ci,pdrop=float(X2.sf(ci,n-2)),idrop=i)
    for jit in(.1,.2,.4,.8):   # extra jitter needed
        if o['p1']<1e-3 and 'jit' not in o:
            z=Star(el[(t['sid'],t['st'])],jd,V,np.hypot(e,jit)); cj,_=z.fixed(sg,[y,np.zeros(s.d)]); 
            if X2.sf(cj,n-1)>1e-3: o['jit']=jit
    out[k[0]+k[1]]=o
json.dump(out,open(FN,'w'),default=float); print('RESULT refit',len(out),'of',len(R),'%.0f s'%(time.time()-t00))
