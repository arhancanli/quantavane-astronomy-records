# (1) limit on the first echo at every depth of the surface, thermal and flat reflectivity, all 42 events and without GW250114; (2) loudness by frequency band (what a band-by-band limit could reach)
import numpy as np,json,os,sys
from scipy.special import i0e
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; O=E+'check2/out/'; EV=json.load(open(E+'data/ev.json')); X=np.arange(.20,1.281,.015); rg=np.random.default_rng(4)
AB={'L':np.linspace(0,1.2,241),'R':np.linspace(0,.6,241)}; out={}; NB=100
def one(n,k):
    P=np.load(O+n+'.npz'); r=json.loads(str(P['r'])); D=[d for d in ('H1','L1') if 'C_'+d in P.files]; s={'L':'p','R':'R'}[k]; R=np.sqrt(sum(r[s+d] for d in D)); Z=sum(P[('L_' if k=='L' else 'ZR_')+d] for d in D)/R; B=sum(P[('LB_' if k=='L' else 'BR_')+d] for d in D)/R; B=B[np.abs(B).max(1)<6]; B=B[rg.integers(len(B),size=NB)]
    q=np.sqrt(1-P['a']**2); st=float(np.hypot(P['sM']/P['Mf'],P['a']*P['sa']/q**3/(1+1/q))); dt=float(P['dt']); lon=P['lon']; z=np.abs(np.vstack([Z[None],B])); A=AB[k]; L=np.full((len(X),NB+1,len(A)),0.)
    for i,x in enumerate(X):
        w=np.hypot(st*x,.006); u=(lon/dt-x)/w; j=np.abs(u)<=2
        if lon.max()/dt<x or lon.min()/dt>x or j.sum()<2: L[i]=np.nan; continue
        p=np.exp(-.5*u[j]**2); p/=p.sum()
        for m,a in enumerate(A): y=a*R*z[:,j]; e=np.log(i0e(y))+y-(a*R)**2/2; t=e.max(1); L[i,:,m]=np.log((p*np.exp(e-t[:,None])).sum(1))+t
    return L
def lim(L,A): # flat prior in the complex plane: closest simple recipe to CLs
    w=np.exp(L-L.max(-1,keepdims=True))*A; c=np.cumsum(w,-1); return np.array([[np.interp(.9,c[i,j]/c[i,j,-1],A) for j in range(L.shape[1])] for i in range(L.shape[0])])
from collections import defaultdict
for k in 'LR':
    S=0; SG=0; c=np.zeros(len(X),int)
    for n in EV:
        L=np.nan_to_num(one(n,k)); S=S+L; c+=np.any(L!=0,axis=(1,2))
        if 'GW250114' in n: G=L
    u=lim(S,AB[k]); g=lim(G,AB[k]); w=lim(S-G,AB[k]); mx=S.max(-1); pb=(mx[:,1:]>=mx[:,:1]).mean(1); glob=(mx[:,1:].max(0)>=mx[:,0].max()).mean(); out[k]=dict(x=X.tolist(),obs=u[:,0].tolist(),exp=np.percentile(u[:,1:],[16,50,84],axis=1).tolist(),G114=g[:,0].tolist(),without=w[:,0].tolist(),p=pb.tolist(),n=c.tolist())
    i1=np.argmin(abs(X-1)); print({'L':'thermal +','R':'flat'}[k],'at the Planck depth: %.3f (expected %.3f); over all depths: highest limit %.3f at x=%.2f, median %.3f, expected median %.3f; largest excess ln L %.2f at x=%.2f A=%.2f, chance somewhere %.2f; GW250114 alone at Planck %.3f, highest %.3f'%(u[i1,0],np.median(u[i1,1:]),u[:,0].max(),X[u[:,0].argmax()],np.median(u[:,0]),np.median(u[:,1:]),mx[:,0].max(),X[mx[:,0].argmax()],AB[k][S[mx[:,0].argmax(),0].argmax()],glob,g[i1,0],g[:,0].max()),flush=True)
json.dump(out,open(E+'check2/map.json','w')); print('RESULT map')
