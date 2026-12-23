"""Steps: controls (matched quasars, injections, stars), blind (candidates, hidden phase), open. usage: bhp_eval.py controls|blind|open"""
import sys,json,os,time,numpy as np; sys.path.insert(0,'code'); import bhp_core as c, bhp_new as nw
S=json.load(open('data/targets.json')); E=c.ephem_cache(); Z=c.zs(); step=sys.argv[1]; USE=sys.argv[2] if len(sys.argv)>2 else 'GZ'; SX='' if USE=='GZ' else '_'+USE; IDS=list(range(1,112))
def eph(n,var='drawn'): e=E[n]; return (e['P_drawn'],e['tmax_d'],e['A_d']) if var=='drawn' else (e['P'],e['tmax'],e['A'])
def drawall():
    f='data/draws.npz'
    if os.path.exists(f): return dict(np.load(f))
    o={}
    for n in IDS: t,y,k=c.old(n); o[str(n)]=c.draws(t,y,k,Z[n],eph(n)[0],eph(n)[1],np.random.default_rng(1000+n))[0]
    np.savez(f,**o); return o
DR=drawall()
def noise(tid,z,use='GZ'):
    f=f'data/noise_{use}.json'; J=json.load(open(f)) if os.path.exists(f) else {}
    if tid not in J:
        d=nw.load(S[tid]['gid'],S[tid]['oid'],use)
        if d is None or len(d[0])<15: J[tid]=None
        else: s,tau,j=c.fitnoise(*d,z); J[tid]=[float(s),float(tau),[float(x) for x in j]]
        json.dump(J,open(f,'w'))
    return None if J[tid] is None else (J[tid][0],J[tid][1],np.array(J[tid][2]))
def rows(pre,var='drawn',use='GZ',inj=None,ids=IDS,rng=None,draws=None):
    R=[];X={}
    for n in ids:
        tid=('G15_%03d' if pre=='G' else 'Q%03d')%n
        if tid not in S: continue
        nz=noise(tid,Z[n],use)
        if nz is None: continue
        t,y,e,k,g=nw.load(S[tid]['gid'],S[tid]['oid'],use); P,tm,A=eph(n,var); D=DR[str(n)]
        if var=='refit': f=np.median(D[:,0]); P=1/f; q=np.abs(D[:,0]-f)<np.std(D[:,0]); a,b=D[q,1].mean(),D[q,2].mean(); tm=tm+np.arctan2(b,a)/(2*np.pi*f); A=np.hypot(a,b)
        if inj is not None: d=D[rng.integers(len(D))]; ph=2*np.pi*d[0]*(t-eph(n)[1])-np.arctan2(d[2],d[1]); y=y-inj*A*np.cos(ph)
        for s,o in enumerate(c.seg_ab(t,y,e,k,g,nz,P,tm)):
            if o: R.append((n-1,o['ab'],o['C'],A,c.kappa(D,o['t'],P,tm))); X[(n,s)]=o
    return R,X
def summ(R,tag,rng,nn=20000):
    Q=c.pack(R); F=c.share(R); N=c.null1(Q,nn,rng,111); u=np.unique(Q[:,0]); B=[]
    for _ in range(2000):
        w=np.bincount(rng.integers(0,len(u),len(u)),minlength=len(u)); m=w[np.searchsorted(u,Q[:,0])]; s2=Q[:,3]/Q[:,6]**2+.04; B.append((m*Q[:,7]*Q[:,1]/Q[:,6]/s2).sum()/(m*Q[:,7]**2/s2).sum())
    r=dict(F=round(F,4),n1w=round(N.std(),4),n1p=float((N>=F).mean()),boot=round(np.std(B),4),nobj=len(u),nrow=len(Q)); print(tag,r,flush=True); return r
if __name__=='__main__':
    rng=np.random.default_rng(20261223); out={}
    if step=='controls':
        R,X=rows('Q',use=USE); out['matched quasars']=summ(R,'C3 matched quasars, no sine',rng)
        ch=[(np.array(o['ab'])@np.linalg.solve(o['C'],o['ab']))/2 for o in X.values()]; out['infl']=float(np.mean(ch)); print('reduced chi2 of (a,b) in matched quasars: mean %.2f median/0.69 %.2f'%(np.mean(ch),np.median(ch)/.693),'segment chi2/dof median %.2f'%np.median([o['chi'] for o in X.values()]))
        for a in (1.,.5):
            FF=[c.share(rows('Q',use=USE,inj=a,rng=rng)[0]) for _ in range(12)]; out['inj%.1f'%a]=[float(np.mean(FF)),float(np.std(FF))]; print('C2 sines of %.1f x published size added: F = %.3f, spread %.3f (12 rounds)'%(a,np.mean(FF),np.std(FF)),flush=True)
        json.dump(out,open('data/controls_out%s.json'%SX,'w'),indent=1)
    if step=='blind':
        import secrets
        f='data/hidden_phase.json'
        if not os.path.exists(f): json.dump([2*np.pi*secrets.randbelow(10**9)/1e9 for _ in IDS],open(f,'w'))
        h=np.array(json.load(open(f))); R,X=rows('G',use=USE); RR=[]
        for i,ab,C,A,k in R: M=np.array([[np.cos(h[i]),np.sin(h[i])],[-np.sin(h[i]),np.cos(h[i])]]); RR.append((i,M@ab,M@C@M.T,A,k))
        summ(RR,'BLIND (hidden phases) candidates',rng); k=np.array([r[4] for r in R]); s=np.array([r[0] for r in R]); print('rows',len(R),'kappa>0.1:',(k>.1).sum(),'mean kappa of those %.2f'%k[k>.1].mean())
    if step=='open':
        for var,use in ((('drawn','GZ'),('table','GZ'),('refit','GZ'),('drawn','G'),('drawn','Z')) if USE=='GZ' else (('drawn',USE),('table',USE),('refit',USE))):
            R,X=rows('G',var,use); out[var+use]=summ(R,'OPEN %s %s'%(var,use),rng)
            if var=='drawn' and use==USE:
                json.dump([[int(i)+1,list(map(float,ab)),np.array(C).tolist(),float(A),float(k)] for i,ab,C,A,k in R],open('data/open_rows%s.json'%SX,'w'))
                ok=[r for r in R if abs(E[r[0]+1]['P_drawn']/E[r[0]+1]['P']-1)<.03]; out['Pagree']=summ(ok,'OPEN only |P drawn/P-1|<0.03',rng); ok=[r for r in R if E[r[0]+1]['lin']==1]; out['linear']=summ(ok,'OPEN only with LINEAR points (long old curves)',rng)
                for lo,hi,nm in((56860,58868,'segment 1'),(58868,63000,'segment 2')): ok=[(n-1,X[(n,s)]['ab'],X[(n,s)]['C'],eph(n)[2],c.kappa(DR[str(n)],X[(n,s)]['t'],*eph(n)[:2])) for (n,s) in X if s==(0 if lo==56860 else 1)]; out[nm]=summ(ok,'OPEN '+nm,rng) if ok else None
        json.dump(out,open('data/open_out%s.json'%SX,'w'),indent=1)
