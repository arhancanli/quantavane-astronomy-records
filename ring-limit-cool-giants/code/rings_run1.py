"""Stage 1: bare transit fits (no density prior), transit times, T14, depth check, transit density. -> {D1}/<id>.json"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,json,time,ringfit as F,ringprep as Q,ringlib as R
D1=os.environ.get('S1','data/s1'); os.makedirs(D1,exist_ok=True); S=pd.read_csv('data/targets.csv').merge(pd.read_csv('data/gaia.csv')[['id','lr','ldiff','mass_flame','radius_flame','mass_flame_spec','radius_flame_spec','ruwe']],on='id',how='left')
def ld(te,src): 
    x=np.clip((te-5800)/1000,-2,1.5); return (np.clip(.41-.13*x,.15,.7),.25+.03*x) if src=='kepler' else (np.clip(.29-.11*x,.1,.5),.26+0*x)
def dur(p,P):
    a=R.ar(p[2],P); s=np.sqrt(max((1+np.exp(p[0]))**2-p[1]**2,1e-4)); return P/np.pi*np.arcsin(min(1,s/a))
if __name__=='__main__':
    want=sys.argv[1:]
    for r in S.itertuples():
        if want and r.kind not in want and r.id not in want: continue
        o=f'{D1}/{r.id}.json'; f=f'data/lc/{r.id}.npz'
        if os.path.exists(o) or not os.path.exists(f): continue
        t0=time.time(); L=dict(np.load(f)); L['c']=np.atleast_1d(L['c']); T=min(r.T14h/24,.45*r.pl_orbper)
        try:
            u=ld(r.Te,r.src); ttv=None
            for it in range(3):
                O,tt,n,W=Q.prep(L,r,ttv=ttv,T14=T)
                if ttv is None: ttv=tt
                if not n: break
                C=F.Curve(Q.fold(O,T),r.pl_orbper,T,W); lr0=np.log(1.41*r.Ms/r.Rs**3); f1=F.bare(C,[np.log(r.k0),.3,lr0,u[0],u[1],0],F.Prior(u)); p=f1[0]; T2=dur(p,r.pl_orbper)
                M=lambda x,cad,p=p,C=C: np.interp(x,C.x,1-R.raw(*R.path(C.x,C.P,p[1],p[2]),np.exp(p[0]),p[3],p[4]),1,1)
                if it<2:      # Amendment 3: wide search of every middle with the fitted shape
                    Z=2454833. if r.src=='kepler' else 2457000.; RG=min(.12*r.pl_orbper,2.)
                    for m_ in list(ttv):
                        tc=r.T0-Z+m_*r.pl_orbper; g=np.abs(L['t']-tc)<RG+W; tt,ff=L['t'][g]-tc,L['f'][g].astype(float)
                        if g.sum()<30: continue
                        nn=1.4826*np.median(np.abs(np.diff(ff)-np.median(np.diff(ff))))/1.414+1e-7; ds=np.r_[ttv[m_],np.arange(-RG,RG,T/40)]; ga=np.zeros(len(ds))
                        for a,d in enumerate(ds):
                            x=tt-d; h=np.abs(x)<W; ins=np.abs(x)<T/2
                            if ins.sum()<.7*T/(L['c'][g][0]/1440) or h.sum()<20: continue
                            A_=np.vander(x[h]/W,2); mm=M(x[h],0); y0=ff[h]; r0=y0-A_@np.linalg.lstsq(A_,y0,rcond=None)[0]; y1=y0/mm; r1=(y1-A_@np.linalg.lstsq(A_,y1,rcond=None)[0]); ga[a]=(np.minimum((r0/nn)**2,49).sum()-np.minimum((r1/nn)**2,49).sum())
                        a=int(np.argmax(ga))
                        if a and ga[a]>36 and ga[a]>1.5*max(ga[0],0): ttv[m_]=float(ds[a])
                    O,_,n,W=Q.prep(L,r,ttv=ttv,T14=T)
                    if not n: break
                # refine each middle with the fitted shape
                for m_ in [q[4] for q in O]:
                    q=[z for z in O if z[4]==m_][0]; ds=np.linspace(-.06*T,.06*T,49); w=[np.sum(np.minimum(((q[1]-M(q[0]-d,0))/q[2])**2,16)) for d in ds]; i=int(np.argmin(w)); d=ds[i]
                    if 0<i<48: c=np.polyfit(ds[i-1:i+2],w[i-1:i+2],2); d=-c[1]/2/c[0]
                    ttv[m_]+=d-0*p[5]
                ch=abs(T2/T-1); T=np.clip(T2,.5*T,2*T)
                if it and ch<.03: break
            if not n: json.dump(dict(id=r.id,n=0),open(o,'w')); print(r.id,r.kind,'no usable transit',flush=True); continue
            O,tt,n,W=Q.prep(L,r,ttv=ttv,T14=T); C=F.Curve(Q.fold(O,T),r.pl_orbper,T,W); p,c,J,res=F.bare(C,p,F.Prior(u)); cov=np.linalg.pinv(J.T@J); nn=len(C.y); k=np.exp(p[0]); sn=k*k/np.sqrt(1/np.sum(1/C.e[np.abs(np.concatenate([g[0] for g in C.g]))<T/2]**2))
            json.dump(dict(id=r.id,n=n,P=r.pl_orbper,T14=float(T),W=float(W),p=list(map(float,p)),ep=list(map(float,np.sqrt(np.diag(cov)))),chi2=float(c),N=nn,sn=float(sn),k0=r.k0,ttv={str(a):float(b) for a,b in ttv.items()},lrG=r.lr,kind=r.kind,src=r.src),open(o,'w'))
            print(r.id,r.kind,r.src,'n%d'%n,'S/N %.0f'%sn,'k/k0 %.3f'%(k/r.k0),'b %.2f'%p[1],'lnrho-G %.2f+-%.2f'%(p[2]-r.lr,np.sqrt(cov[2,2])),'chi2r %.2f'%(c/nn),'%.0fs'%(time.time()-t0),flush=True)
        except Exception as x: print('ERR',r.id,repr(x)[:120],flush=True)
    print('RESULT stage1 done',flush=True)
