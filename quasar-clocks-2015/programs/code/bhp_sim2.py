"""End-to-end test of the mixture statistic and of single exclusions, on the REAL dates: old curve simulated -> published-style sine fitted -> prediction draws -> later data -> ln factor. usage: bhp_sim2.py ROUNDS"""
import sys,os,json,time,numpy as np; sys.path.insert(0,'code'); ROUNDS=int(sys.argv[1]); sys.argv=['x','none']
import bhp_core as c, bhp_new as nw, bhp_eval as ev, bhp_mix as mx
src=open('code/bhp_sim.py').read(); exec(src[src.index('def bestsine'):src.index('for rd in range')])
E,Z,S=ev.E,ev.Z,ev.S; o='data/sim2_out.json'; res=json.load(open(o)) if os.path.exists(o) else {}
def lnB(D,segs,P,tm,A):
    l0=0.; l1=np.zeros(len(D)); u=0
    for q in segs:
        if not q: continue
        x=2*np.pi*(q['t']-tm)/P; H=np.c_[np.ones(len(x)),-np.cos(x),-np.sin(x)]; ph=2*np.pi*D[:,0][:,None]*(q['t']-tm)[None,:]-np.arctan2(D[:,2],D[:,1])[:,None]; w=np.linalg.lstsq(H,-A*np.cos(ph).T,rcond=None)[0][1:]; C=mx.infl*q['C']; l0+=float(mx.ln2(q['ab'][None,:],C)[0]); l1+=mx.ln2(q['ab'][None,:]-w.T,C); u+=1
    m=l1.max(); return float(m+np.log(np.mean(np.exp(l1-m)))-l0) if u else None
for rd in range(ROUNDS):
    for law,s0 in(('sine',.12),('sine',.07),('drw',.12),('steep',.12)):
        key=f'{law}_{s0}_{rd}'
        if key in res: continue
        rng=np.random.default_rng([99,rd,int(s0*100),dict(drw=1,steep=2,sine=3)[law]]); R=[];B={};BG={}; t0=time.time()
        for n in ev.IDS:
            sid=S['G15_%03d'%n]; d=nw.load(sid['gid'],sid['oid'])
            if d is None or len(d[0])<15: continue
            tn,_,en,kn,gn=d; to,yo,ko=c.old(n); T=np.r_[to,tn]; A=E[n]['A_d']; s=s0*np.exp(.35*rng.standard_normal()); tau=250*(1+Z[n])*np.exp(.7*rng.standard_normal()); M=2000 if law!='sine' else 200
            L=np.linalg.cholesky((c.cov(T,s,tau) if law!='steep' else c.cov(T,s,1.5*tau,'steep'))+1e-6*np.eye(len(T))); no=len(to); z=rng.standard_normal((len(T),M)); Yo=L[:no,:no]@z[:no]+.03*rng.standard_normal((no,M)); wt=np.zeros(len(T))
            if law=='sine': wt=-A*np.cos(2*np.pi*T/E[n]['P_drawn']-rng.uniform(0,2*np.pi)); Yo=Yo+wt[:no,None]
            f,Pp,_=bestsine(to,Yo,ko,np.ptp(to)/1.5); j=int(np.argmax(f)) if law!='sine' else int(np.argsort(f)[int(rng.integers(100,200))])
            yn=L[no:]@z[:,j]+wt[no:]+np.hypot(en,.01)*rng.standard_normal(len(tn)); P,tm,Af=finefit(to,Yo[:,j],ko,Pp[j]); D,_=c.draws(to,Yo[:,j],ko,Z[n],P,tm,rng,200,fast=True); nz=c.fitnoise(tn,yn,en,kn,gn,Z[n],fast=True); sg=c.seg_ab(tn,yn,en,kn,gn,nz,P,tm)
            for q in sg:
                if q: R.append((n-1,q['ab'],q['C'],Af,c.kappa(D,q['t'],P,tm)))
            v=lnB(D,sg,P,tm,Af); 
            if v is not None: B[n]=v
        b=np.array(list(B.values())); fm=mx.shareL(B); res[key]=dict(F=float(c.share(R)),f=[float(x) for x in fm],excl=float((b<-3).mean()),excl100=float((b<-np.log(100)).mean()),up=float((b>np.log(10)).mean()),n=len(b)); json.dump(res,open(o,'w'),indent=0); print(key,'F %.2f'%res[key]['F'],'mixture best %.2f (%.2f to %.2f)'%(fm[0],fm[1],fm[3]),'ln factor < -3: %.2f'%res[key]['excl'],'> ln 10: %.2f'%res[key]['up'],'%.0f s'%(time.time()-t0),flush=True)
for law in('sine_0.12','sine_0.07','drw_0.12','steep_0.12'): x=[v for k,v in res.items() if k.startswith(law)]; print('RESULT',law,'rounds',len(x),'F %.3f +- %.3f'%(np.mean([v['F'] for v in x]),np.std([v['F'] for v in x])),'mixture f %.3f +- %.3f'%(np.mean([v['f'][0] for v in x]),np.std([v['f'][0] for v in x])),'excluded %.3f'%np.mean([v['excl'] for v in x]),'at 1/100 %.3f'%np.mean([v['excl100'] for v in x]),'factor>10 %.3f'%np.mean([v['up'] for v in x]))
