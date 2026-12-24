"""VARIANT written after the first result: each transit alone, only 90 minutes on both sides, own baseline. Light curves -> depth of e and b per visit and channel (RULE.md, 'Light curves'). Prints quality numbers only, no gas number."""
import numpy as np,glob,re,sys,json
P={ # radius ratio, period d, a/Rs, impact (Agol et al. 2021)
 1:(.08590,1.510826,20.843,.095),2:(.08440,2.421937,28.549,.109),3:(.06063,4.049219,40.216,.063),4:(.07079,6.101013,52.855,.191),5:(.08040,9.207540,69.543,.312),6:(.08692,12.352446,84.591,.379),7:(.05809,18.772866,111.817,.378)}
AG=np.array([[float(x) for x in l.split()[:3]] for l in open('data/agol/dbf1.txt') if re.match(r'^\d\.0 ',l)])
def basis(p):
    z=np.r_[np.linspace(0,1-p,120)[:-1],np.linspace(1-p,1+p,200)]; x,w=np.polynomial.legendre.leggauss(200); B=np.zeros((3,len(z)))
    for i,q in enumerate(z):
        a,b=max(0.,q-p),min(1.,q+p); th=(x+1)*np.pi/2; r=(a+b)/2-(b-a)/2*np.cos(th); dr=(b-a)/2*np.sin(th)*np.pi/2*w; r=np.clip(r,1e-9,1)
        if q<1e-9: arc=np.where(r<=p,2*np.pi,0.)
        else: arc=2*np.arccos(np.clip((q*q+r*r-p*p)/(2*q*r),-1,1))
        m=np.sqrt(np.maximum(1-r*r,0)); f=r*arc*dr/np.pi/p**2; B[0,i]=f.sum(); B[1,i]=(f*(1-m)).sum(); B[2,i]=(f*(1-m)**2).sum()
    z=np.r_[z,1+p+1e-6,50]; return z,np.c_[B,np.zeros((3,2))]
BS={k:basis(v[0]) for k,v in P.items()}
def shape(t,pl,t0,u):  # blocked light / k^2, derivative to u1,u2; 30 s smearing with 5 points
    p,Per,a,b=P[pl]; o=0;d1=0;d2=0
    for s in np.linspace(-.4,.4,5)*30/86400:
        ph=2*np.pi*(t+s-t0)/Per; zz=np.where(np.cos(ph)>0,a*np.sqrt(np.sin(ph)**2+(b/a*np.cos(ph))**2),49); B=[np.interp(zz,BS[pl][0],q) for q in BS[pl][1]]
        N=B[0]-u[0]*B[1]-u[1]*B[2]; M=1-u[0]/3-u[1]/6; o=o+N/M/5; d1=d1+(-B[1]/M+N/3/M**2)/5; d2=d2+(-B[2]/M+N/6/M**2)/5
    return o,d1,d2
def load(v):
    fs=sorted(glob.glob(f'data/lc/jw{v}001_*.npz')); Z=[np.load(f) for f in fs]; t=np.concatenate([z['t'] for z in Z]); o=np.argsort(t); F=np.concatenate([z['F'] for z in Z])[o]; N=np.median(np.concatenate([z['N'] for z in Z]),0); return t[o]-49999.5+0.0,F,N,Z[0]['ed']   # BJD-2450000
VIS=['01331001','01331002','01331003','01331104','06456001','06456003','06456015','06456004','06456005','06456002','09256006','09256008','09256009','09256007','09256010','09256011','12492001','09256012','09256013']
def PAIRS(vs): return [(v,4) for v in vs]+[(v,1) for v in vs if not v.startswith('01331')]
def rm(x,n): k=np.ones(n); return np.convolve(x,k,'same')/np.convolve(np.ones(len(x)),k,'same')
def solve(X,y,w,pr=None):
    A=(X*w[:,None]).T@X
    if pr is not None: A=A+np.diag(pr)
    C=np.linalg.inv(A+1e-7*np.eye(len(A))); return C@((X*w[:,None]).T@y),C
WIN=90.
def prep(vt,cedge,inj=None,cm=True):
    v,tg=vt
    t,F,N,ed=load(v); t1=t; k0,k1=np.searchsorted(ed,1.65-1e-6),np.searchsorted(ed,5.15-1e-6); f=np.array([(F[:,a:b]*N[a:b]).sum(1)/N[a:b].sum() for a,b in zip(cedge[:-1],cedge[1:])]).T
    ha=F[:,-1]; W=(F[:,k0:k1]*N[k0:k1]).sum(1); ok=np.isfinite(W)&(W>0)&np.isfinite(ha); t,f,ha,W=t[ok],f[ok],ha[ok],W[ok]; W=W/np.median(W); ha=rm(ha/np.median(ha)-1,3)
    pls=[(int(a),c) for a,_,c in AG if t[0]-.06<c<t[-1]+.06]; pls=[(p,c) for p,c in pls if (np.interp(t,[c-.02,c-.0199,c+.0199,c+.02],[0,1,1,0])>0).sum()>10]
    mid=[c for p,c in pls if p==tg][0]-(.0016 if tg==4 else 0); h=(55.76 if tg==4 else 36.06)/2+WIN; q=np.abs(t-mid)*1440<h; t,f,ha,W=t[q],f[q],ha[q],W[q]; W=W/np.median(W); pls=[(p,c) for p,c in pls if p==tg or t[0]-.012<c<t[-1]+.012]
    tau=(t-t.mean())/(np.ptp(t)/2); T0=[c for _,c in pls]; u=(.12,.25); D=[P[p][0]**2 for p,_ in pls]
    if inj is not None:
        i=[k for k,(p,_) in enumerate(pls) if p==4][0]; f=f*(1-inj[None]*1e-6*shape(t,4,T0[i],u)[0][:,None])
    w=np.ones(len(t))
    for it in range(8):
        X=[np.ones(len(t)),tau,tau**2,ha]; 
        for (p,_),c,d in zip(pls,T0,D):
            s=shape(t,p,c,u)[0]; ds=(shape(t,p,c+2e-5,u)[0]-shape(t,p,c-2e-5,u)[0])/4e-5; X+=[-s,-d*ds]
        X=np.array(X).T; pr=np.zeros(X.shape[1]); pr[5::2]=1/.003**2*1e-6; b,C=solve(X,W,w,pr); r=W-X@b; sg=1.4826*np.median(np.abs(r-np.median(r))); w=np.where(np.abs(r)<5*sg,1.,1e-3)
        for k in range(len(pls)): T0[k]+=np.clip(b[5+2*k],-.004,.004); D[k]=b[4+2*k]
    base=X[:,:4]@b[:4]; mod=X[:,4::2]@b[4::2]; res=(W-mod)/base-1; CM=rm(res,11) if cm else np.zeros(len(t)); good=w>.5
    return dict(tg=tg,v=v,t=t,tau=tau,f=f,ha=ha,CM=CM,pls=[p for p,_ in pls],T0=T0,T0f=[c for _,c in pls],D=D,good=good,rmsW=np.std(res[good])*1e6,cm=cm)
def fit(vs,cedge,wl,inj=None,cm=True,verbose=True):
    V=[prep(v,cedge,inj,cm) for v in PAIRS(vs)]; vs=[d['v'] for d in V]; nc=len(cedge)-1; E=[(i,V[i]['pls'].index(4)) for i in range(len(V)) if V[i]['tg']==4]; Bb=[(i,j) for i in range(len(V)) for j,p in enumerate(V[i]['pls']) if p==1 and V[i]['tg']==1]
    ne,nb=len(E),len(Bb); pos={('e',i):k for k,(i,_) in enumerate(E)}; posb={x:ne+k for k,x in enumerate(Bb)}; out=np.zeros((nc,ne+nb)); cov=np.zeros((nc,ne+nb,ne+nb)); U=np.zeros((nc,2)); BE=np.zeros((nc,len(V))); SG=np.zeros((nc,len(V)))
    for c in range(nc):
        u0=np.array([np.interp(wl[c],[1.65,2.5,3.5,5.1],[.16,.10,.07,.05]),np.interp(wl[c],[1.65,2.5,3.5,5.1],[.33,.25,.18,.14])]); u=u0.copy(); base=[np.median(d['f'][:,c])*np.ones(len(d['t'])) for d in V]; W8=[None]*len(V); Dv=[list(d['D']) for d in V]
        for it in range(4):
            n=ne+nb+2; A=np.zeros((n,n)); y=np.zeros(n); A[-2,-2]+=1/.1**2; A[-1,-1]+=1/.1**2; y[-2:]+=(u0-u)/.1**2; keep=[]
            for i,d in enumerate(V):
                g=d['f'][:,c]/base[i]-1; nu=[np.ones(len(g)),d['tau'],d['tau']**2,d['ha']]+([d['CM']] if d['cm'] else []); S=[shape(d['t'],p,q,u) for p,q in zip(d['pls'],d['T0'])]; M=[];ix=[]; du1=0;du2=0
                for j,p in enumerate(d['pls']):
                    if p==4 and d['tg']==4: M.append(-S[j][0]); ix.append(pos[('e',i)])
                    elif p==1 and d['tg']==1: M.append(-S[j][0]); ix.append(posb[(i,j)])
                    else: nu.append(-S[j][0])
                    du1=du1-Dv[i][j]*S[j][1]; du2=du2-Dv[i][j]*S[j][2]
                M+=[du1,du2]; ix+=[n-2,n-1]; M=np.array(M).T; Nu=np.array(nu).T
                if W8[i] is None: W8[i]=np.where(d['good'],1.,0.)/np.var(np.diff(g)[d['good'][1:]])*2
                w=W8[i]; Q=(Nu*w[:,None]).T; NN=np.linalg.inv(Q@Nu+1e-12*np.eye(Nu.shape[1])); MM=(M*w[:,None]).T; a=MM@M-MM@Nu@NN@(Q@M); r=MM@g-MM@Nu@NN@(Q@g); A[np.ix_(ix,ix)]+=a; y[ix]+=r; keep.append((M,Nu,NN,Q,g,ix))
            C=np.linalg.inv(A); x=C@y; u=u+np.clip(x[-2:],-.1,.1)
            for i,(M,Nu,NN,Q,g,ix) in enumerate(keep):
                d=V[i]; co=NN@(Q@(g-M@x[ix])); r=g-M@x[ix]-Nu@co; nb0=4; base[i]=base[i]*(1+Nu[:,:3]@co[:3]); q=d['good']; s=1.4826*np.median(np.abs(r[q]-np.median(r[q]))); q=q&(np.abs(r)<4.5*s); s=np.std(r[q]); rr=np.where(q,r,np.nan); m=len(r)//20; b20=np.nanmean(rr[:m*20].reshape(m,20),1); be=max(1.,np.nanstd(b20)/(s/np.sqrt(20))); BE[c,i]=be; SG[c,i]=s; W8[i]=np.where(q,1.,0.)/(s*be)**2
                k=0
                for j,p in enumerate(d['pls']):
                    if p==d['tg']: Dv[i][j]=x[ix[k]]; k+=1
                    else: Dv[i][j]=co[4+int(d['cm'])+sum(1 for q_ in d['pls'][:j] if q_!=d['tg'])]
        out[c]=x[:-2]*1e6; cov[c]=C[:-2,:-2]*1e12; U[c]=u
    if verbose:
        print('LD u1',np.round(U[:,0],2)[::4],'u2',np.round(U[:,1],2)[::4])
        for i,d in enumerate(V):
            ke=[k for (a,k) in pos.items() if a==('e',i)]; kb=[posb[x] for x in Bb if x[0]==i]; print(d['v'],d['tg'],'planets',d['pls'],'white rms %4.0f'%d['rmsW'],'dt(s) vs forecast',np.round((np.array(d['T0'])-np.array(d['T0f']))*86400).astype(int),'white depth',np.round(np.array(d['D'])*1e6).astype(int),'red med %.2f max %.2f'%(np.median(BE[:,i]),BE[:,i].max()),'err e at 4.3um %.0f'%(np.sqrt(cov[np.argmin(abs(wl-4.3)),ke[0],ke[0]]) if ke else 0),flush=True)
    return dict(D=out,C=cov,U=U,beta=BE,sg=SG,e=np.array([vs[i] for i,_ in E]),b=np.array([vs[i] for i,_ in Bb]),wl=wl)
def edges(step=2): 
    ed=np.round(np.arange(.6,5.3001,.05),3); a=np.searchsorted(ed,1.65-1e-6); e=np.arange(a,a+71,step); return e,(ed[e[1:]]+ed[e[:-1]])/2
if __name__=='__main__':
    vs=[v for v in VIS if (sys.argv[1]=='all' or v in sys.argv[1].split(','))]; st=int(sys.argv[3]) if len(sys.argv)>3 else 2; e,wl=edges(st); R=fit(vs,e,wl,cm='nocm' not in sys.argv); np.savez(sys.argv[2],**R); print('RESULT',len(R['e']),'transits of e',len(R['b']),'of b')
