"""usage: ref3_blind.py measure|open  -- 40 candidates + 40 matched quasars by hash, 8 phase versions each, one true (time shift 0), key sealed by hash."""
import sys,hashlib,secrets,json,time,numpy as np; sys.path.insert(0,'check2'); import ref2_core as r
if sys.argv[1]=='measure':
    t0=time.time(); NN={}; 
    for pre in 'GQ':
        c=[]
        for n in range(1,112):
            tid=('G15_%03d' if pre=='G' else 'Q%03d')%n
            if tid in r.TG:
                d=r.new(tid)
                if d is not None and len(d[0])>=20: c.append((hashlib.sha256(('referee-24dec-'+tid).encode()).hexdigest(),n,tid,d))
        c.sort(key=lambda x:x[0]); NN[pre]=c; print(pre,'usable',len(c),'with ZTF',sum(1 in x[3][3] for x in c))
    key={};res=[]
    for pre in 'GQ':
        for rank,(hh,n,tid,d) in enumerate(NN[pre]):
            P=float(r.EPH[n]['P']); z=r.ZZ[n]; o=r.old(n); T=np.ptp(o[0]); fs=r.freqs(P,T); so=r.white(*o,z); sn=r.white(*d,z); S=[P*secrets.randbelow(10**6)/1e6 for _ in range(7)]; j=secrets.randbelow(8); S.insert(j,0.); key[tid]=j
            out,cell=r.score(r.suff(*o,so[2],fs),r.suff(*d,sn[2],fs),fs,z,S); V=[]
            for lb,m,wj in out: V.append([float(lb)]+[float(x) for x in r.slope(d,sn[2],fs,m,cell)])
            res.append(dict(tid=tid,n=n,rank=rank,V=V,noise_old=[so[0],so[1],*so[2]],noise_new=[sn[0],sn[1],*sn[2]],cell=cell,nold=len(o[0]),nnew=len(d[0])))
    json.dump(res,open('check2/out/blind_res.json','w')); json.dump(key,open('check2/out/KEY_sealed.json','w'))
    for f in('blind_res.json','KEY_sealed.json'): print(f,hashlib.sha256(open('check2/out/'+f,'rb').read()).hexdigest())
    print('objects',len(res),'G',sum(x['tid'][0]=='G' for x in res),'versions',set(len(x['V']) for x in res),'median sigma new G %.3f Q %.3f, old G %.3f'%tuple(np.median([x[a][0] for x in res if x['tid'][0]==p]) for a,p in(('noise_new','G'),('noise_new','Q'),('noise_old','G'))),'%.0f s'%(time.time()-t0))
    A=np.array([v for x in res for v in x['V']]); print('all versions pooled: lnB median %.2f, share > ln10: %.3f'%(np.median(A[:,0]),(A[:,0]>np.log(10)).mean()))
else:
    res=json.load(open('check2/out/blind_res.json')); key=json.load(open('check2/out/KEY_sealed.json')); rng=np.random.default_rng(3)
    for pre,lim in(('G',40),('Q',40),('G',999),('Q',999)):
        L=[x for x in res if x['tid'][0]==pre and x['rank']<lim]; V=np.array([x['V'] for x in L]); j=np.array([key[x['tid']] for x in L]); i=np.arange(len(L)); tr=V[i,j]; F=[]
        for _ in range(4000): q=rng.integers(0,7,len(L)); q=q+(q>=j); f=V[i,q]; F.append((r.combine(f[:,1],f[:,2]),f[:,0].sum()))
        F=np.array(F); S=r.combine(tr[:,1],tr[:,2]); B=[r.combine(tr[b,1],tr[b,2]) for b in (rng.integers(0,len(L),len(L)) for _ in range(3000))]; m=r.mix(tr[:,0]); fm=np.array([r.mix(V[i,(lambda q:q+(q>=j))(rng.integers(0,7,len(L)))][:,0]) for _ in range(200)])
        print('%s first %d: n=%d | slope %.3f +- %.3f (bootstrap), false phases %.3f +- %.3f, p=%.3f | quarter-cycle slope %.3f | sum lnB true %.1f, false %.1f +- %.1f, p=%.3f | mixture best %.3f, 95%% %.3f (false %.3f) | lnB>ln10: %d, >ln20: %d, <-3: %d'%(pre,lim,len(L),S,np.std(B),F[:,0].mean(),F[:,0].std(),(F[:,0]>=S).mean(),r.combine(tr[:,3],tr[:,4]),tr[:,0].sum(),F[:,1].mean(),F[:,1].std(),(F[:,1]>=tr[:,0].sum()).mean(),*m,fm[:,1].mean(),(tr[:,0]>np.log(10)).sum(),(tr[:,0]>np.log(20)).sum(),(tr[:,0]<-3).sum()))
        if lim>99: print('   best:',[(L[a]['n'],r.EPH[L[a]['n']]['name'][:16],round(tr[a,0],1)) for a in np.argsort(-tr[:,0])[:6]])
