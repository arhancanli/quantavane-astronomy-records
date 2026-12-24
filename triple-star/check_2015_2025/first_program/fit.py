"""frozen test of RULE.md. args: none. Model from triples2/code/joint.py and note/tilt.py, unchanged"""
import sys,os,csv,json; H=os.path.expanduser('WORK/'); O=H+'astronomy-big/confirm/triple421/'; W=H+'astronomy-hunts/triples2/'
sys.argv=['x']; sys.path.insert(0,W+'note'); import tilt; from tilt import evolve,EP,CI,SI,J; import numpy as np
C=np.load(W+'data/chain_1.npz')['C']; X=C[len(C)//2:].reshape(-1,15); rng=np.random.default_rng(5); X=X[rng.choice(len(X),3000,replace=False)]
chi=[]
for x in X: d=J.setup(x); o,_,_=evolve(d,EP,d['cin'],d['dOm']); chi.append((((np.abs(o[:,0])-CI)/SI)**2).sum())
w=np.exp(-.5*(np.array(chi)-min(chi))); w/=w.sum(); S=[J.setup(X[i]) for i in rng.choice(len(X),200,p=w)]; print('samples',len(X),'effective %.0f'%(1/(w**2).sum()),'P %.4f T %.3f'%(np.median([d['P'] for d in S]),np.median([d['T'] for d in S])),flush=True)
def model(t,shift=0.,ns=200):
    """mean extra dip and its spread at times t (BTJD); shift moves the outer clock"""
    m=np.zeros((ns,len(t)))
    for i,d in enumerate(S[:ns]):
        P,T=d['P'],d['T']; u=(t-shift-T)/P; half=np.round(2*u)/2; near=np.abs(u-half)*P<2.5
        # the inner clock must not be shifted: only times relative to the outer orbit move; so the outer phase is moved by moving T
        for k in np.unique(half[near]):
            j=near&(half==k); t0=T+shift+k*P; c,om=evolve(d,t0,d['cin'],d['dOm'])[0][0]; m[i,j]=J.flux(dict(d,cin=c,dOm=om,T=T+shift),t[j],1)
    return m.mean(0),m.std(0)
def ols(y,s,cols):
    A=np.array(cols).T/s[:,None]; C=np.linalg.inv(A.T@A); return C@(A.T@(y/s)),np.sqrt(np.diag(C))
def asas(f):
    R=[r for r in csv.DictReader(l for l in open(O+f) if l[0]!='#') if r['flux'] and r['flux_err']]; t=np.array([float(r['bjd']) for r in R]); t=t-2457000 if t.min()>2.4e6 else t; return t,np.array([float(r['flux']) for r in R]),np.array([r['camera']+r['band'] for r in R])
def prep(t,x,c,M):
    ord_=np.abs(J.ph(t))<.13; keep=np.zeros(len(t),bool); y=np.zeros(len(t)); s=np.ones(len(t))
    for q in np.unique(c):
        j=c==q; g=j&~ord_&(M>-5e-4)
        if g.sum()<40: continue
        m=np.median(x[g]); y[j]=x[j]/m-1; sd=1.4826*np.median(np.abs(y[g])); s[j]=sd; keep|=j&(y<5*sd)&(y>-12*sd)
    return y,s,keep
def fit(t,y,s,c,M):
    cam=np.unique(c); Q=[J.tem(J.ph(t)),M]+[(c==q)*1. for q in cam]; b,e=ols(y,s,Q); r=(y-np.array(Q).T@b)/s; return b[0],e[0],b[1],e[1],(r**2).mean()**.5
if __name__=='__main__':
    P0=77.613; sh=np.array([x for x in np.linspace(0,77.613,212)[1:-1] if min(abs(x),abs(x-P0),abs(x-P0/2))>1.5]); print('shifts',len(sh)); res={}
    for f in ('star','comp0','comp1','comp2','comp3'):
        t,x,c=asas(f+'.csv'); M,sM=model(t); y,s,k=prep(t,x,c,M); n1=(M[k]<-.005).sum(); n2=len(np.unique(np.round(t[k][M[k]<-.005],1)))
        B,eB,A,eA,rms=fit(t[k],y[k],s[k],c[k],M[k]); print('%s rows %d kept %d cams %d scatter %.3f..%.3f | in dip (model below -0.5%%) %d frames, %d visits | B %.2f+-%.2f A %.2f+-%.2f (%.1f sigma) rms %.2f'%(f,len(t),k.sum(),len(np.unique(c[k])),s[k].min(),s[k].max(),n1,n2,B,eB,A,eA,A/eA,rms),flush=True); res[f]=[B,eB,A,eA,int(n1),int(n2)]
        if f=='star':
            Z=[]
            for q in sh: Ms,_=model(t[k],q,12); Z.append(fit(t[k],y[k],s[k],c[k],Ms)[2:4])
            Z=np.array(Z); z=Z[:,0]/Z[:,1]; print('  shifts: significance mean %.2f sd %.2f max %.2f; as high as true: %d of %d; own error x %.2f'%(z.mean(),z.std(),z.max(),(z>=A/eA).sum(),len(z),z.std()),flush=True); np.savez(O+'asas_star.npz',t=t[k],y=y[k],s=s[k],M=M[k],sM=sM[k],z=z)
    # Gaia
    E=json.load(open(W+'data/epoch_EpochPhotometry_421.json')); t=np.array([e['g_obs_time'] for e in E])-1802.5; F=np.array([e['g_flux'] for e in E]); M,sM=model(t); o=J.tem(J.ph(t)); g=(np.abs(J.ph(t))>.13)&(M>-3e-4)&(np.abs(np.abs(J.ph(t))-J.Pi/2)>.13); y=F/np.median(F[g])-1; sd=1.4826*np.median(np.abs(y[g]-np.median(y[g]))); print('GAIA visits',len(t),'clean',g.sum(),'scatter %.4f'%sd)
    for i in np.nonzero((M<-3e-4)|(o<-.008))[0]: print('  BTJD %.3f G %+.4f predicted extra %.4f+-%.4f ordinary %.4f phase %.3f d'%(t[i],y[i],M[i],sM[i],o[i],J.ph(t[i])))
    json.dump(res,open(O+'result.json','w')); print('RESULT done')
