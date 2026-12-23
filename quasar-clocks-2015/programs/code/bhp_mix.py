"""Second statistic: mixture likelihood for the share f. usage: bhp_mix.py controls | open"""
import sys,json,numpy as np; sys.path.insert(0,'code'); step=sys.argv[1]; USE=sys.argv[2] if len(sys.argv)>2 else 'GZ'; SX='' if USE=='GZ' else '_'+USE; sys.argv=['x','none']
import bhp_core as c, bhp_new as nw, bhp_eval as ev
infl=max(1.,json.load(open('data/controls_out%s.json'%SX))['infl']); FG=np.linspace(0,1,201)
def ln2(d,C): L=np.linalg.cholesky(C); u=np.linalg.solve(L,d.T); return -.5*(u**2).sum(0)-np.log(np.diag(L)).sum()
def objects(pre,inj=0.,which=None,rng=None):
    out={}
    for n in ev.IDS:
        tid=('G15_%03d' if pre=='G' else 'Q%03d')%n
        if tid not in ev.S: continue
        nz=ev.noise(tid,ev.Z[n],USE)
        if nz is None: continue
        t,y,e,k,g=nw.load(ev.S[tid]['gid'],ev.S[tid]['oid'],USE); P,tm,A=ev.eph(n); D=ev.DR[str(n)]
        if inj and rng.random()<which: d=D[rng.integers(len(D))]; y=y-inj*A*np.cos(2*np.pi*d[0]*(t-tm)-np.arctan2(d[2],d[1]))
        l0=0.; l1=np.zeros(len(D)); used=0
        for o in c.seg_ab(t,y,e,k,g,nz,P,tm):
            if not o: continue
            x=2*np.pi*(o['t']-tm)/P; H=np.c_[np.ones(len(x)),-np.cos(x),-np.sin(x)]; ph=2*np.pi*D[:,0][:,None]*(o['t']-tm)[None,:]-np.arctan2(D[:,2],D[:,1])[:,None]; q=np.linalg.lstsq(H,-A*np.cos(ph).T,rcond=None)[0][1:]
            C=infl*o['C']; l0+=float(ln2(o['ab'][None,:],C)[0]); l1+=ln2(o['ab'][None,:]-q.T,C); used+=1
        if used: m=l1.max(); out[n]=float(m+np.log(np.mean(np.exp(l1-m)))-l0)
    return out
def shareL(B):
    b=np.array(list(B.values())); L=np.array([np.logaddexp(np.log(max(1-f,1e-300)),np.log(max(f,1e-300))+b).sum() for f in FG]); w=np.exp(L-L.max()); w/=w.sum(); cs=np.cumsum(w); return FG[np.argmax(L)],FG[np.searchsorted(cs,.05)],FG[np.searchsorted(cs,.5)],FG[np.searchsorted(cs,.95)]
if __name__=='__main__':
    rng=np.random.default_rng(77); r={}
    if step=='controls':
        print('inflation of the errors %.2f'%infl); B=objects('Q'); r['Q']=shareL(B); print('matched quasars, no sine: best f %.3f, 5/50/95 percent %.3f %.3f %.3f; objects with factor > 10: %d of %d'%(*r['Q'],sum(v>np.log(10) for v in B.values()),len(B)),flush=True)
        for inj,wh in((1.,1.),(1.,.2),(.5,1.)):
            x=[shareL(objects('Q',inj,wh,rng)) for _ in range(3)]; r[f'{inj}_{wh}']=np.mean(x,0).tolist(); print('sine of %.1f x published size in %.0f percent: best f %.2f, 5/50/95 percent %.2f %.2f %.2f'%(inj,100*wh,*np.mean(x,0)),flush=True)
        json.dump(r,open('data/mix_controls%s.json'%SX,'w'))
    if step=='open':
        B=objects('G'); r=shareL(B); print('OPEN mixture: best f %.3f, 5/50/95 percent %.3f %.3f %.3f'%r,'objects',len(B)); json.dump(dict(f=r,lnB=B),open('data/mix_open%s.json'%SX,'w')); s=sorted(B.items(),key=lambda x:-x[1]); print('largest factors:',[(n,ev.E[n]['name'],round(v,1)) for n,v in s[:10]]); print('ln factor below -3:',sum(v<-3 for v in B.values()),'above +3:',sum(v>3 for v in B.values()))
