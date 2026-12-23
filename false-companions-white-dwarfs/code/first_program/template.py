"""Time-dependent offset between Gaia's two telescopes for blue stars, measured on our own white dwarfs (two halves; every star is corrected with the half it is not in).
After El-Badry et al. 2612.30798, Appendix C, who found it for red dwarfs and noted the opposite sign for blue stars. T_f(t): straight lines between knots, jumps at 3 Jun 2015, 22 Aug 2016, 3 Dec 2018. Amplitude free for every star."""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,'./first_program'); import wdfit as W
from fovtest import fov
EV=np.array([2015.421,2016.642,2018.921])-2017.5; SEG=[(-3.1,EV[0]),(EV[0],EV[1]),(EV[1],EV[2]),(EV[2],2.7)]; KN=[(a,b,max(2,int(round((b-a)/.3))+1)) for a,b in SEG]; NK=sum(n for *_,n in KN)
def design(t,f):
    """matrix (n, 2*NK): value of the piecewise linear function per telescope"""
    M=np.zeros((len(t),2*NK)); o=0
    for a,b,n in KN:
        q=(t>=a)&(t<b); x=(t[q]-a)/(b-a)*(n-1); i=np.minimum(x.astype(int),n-2); w=x-i; r=np.flatnonzero(q)
        for ff in(0,1): m=f[q]==ff; M[r[m],ff*NK+o+i[m]]=1-w[m]; M[r[m],ff*NK+o+i[m]+1]=w[m]
        o+=n
    return M
def build(Ss,Fs,it=8):
    al=np.array([np.clip((S['nu']-1.62)/.2,-1,1.5) for S in Ss]); T=None; dat=[]
    for S,f in zip(Ss,Fs):
        sig=S['e']*1.06; B=W.base(S,5)/sig[:,None]; Q,_=np.linalg.qr(B); y=S['w']/sig; r=y-Q@(Q.T@y); red=(r@r)/(len(y)-5); dat.append((Q,r,design(S['t'],f)/sig[:,None],1/max(red,1)))
    lam=.5*np.eye(2*NK)*len(Ss)/50
    for _ in range(it):
        N=lam.copy(); b=np.zeros(2*NK)
        for a,(Q,r,D,w) in zip(al,dat): X=D-Q@(Q.T@D); N+=w*a*a*X.T@X; b+=w*a*X.T@r
        T=np.linalg.solve(N,b)
        al=[]
        for Q,r,D,w in dat: z=D@T; z=z-Q@(Q.T@z); al.append((z@r)/(z@z+1e-9))
        al=np.array(al); s=np.median(abs(al)); al=np.clip(al/s,-3,3)
    return T*s,al
def attach(S,f,T): S['T']=design(S['t'],f)@T; return S
def get(ids,Ss,path=None):
    """templates from the blue ones (nu>1.68, G 11-16, chi2/dof<8) in two halves by order; returns function half->T"""
    F={i:fov(i) for i in ids}; out=[]
    for h in(0,1):
        L=[(S,F[i]) for k,(i,S) in enumerate(zip(ids,Ss)) if k%2==h and S['nu']>1.68 and S['g']>11 and chi(S)<8]; T,al=build(*zip(*L)); out.append(T); print('template half',h,len(L),'stars, amplitudes 16-84%%: %.2f..%.2f'%tuple(np.quantile(al,[.16,.84])))
    if np.dot(out[0],out[1])<0: out[1]=-out[1]
    print('correlation of the two halves %.3f'%np.corrcoef(out[0],out[1])[0,1]); return out,F
def chi(S,k=1.06,T=False):
    U={q:S[q] for q in S if q!='T' or T}; B=W.base(U,5)/(S['e']*k)[:,None]; y=S['w']/(S['e']*k); Q,_=np.linalg.qr(B); r=y-Q@(Q.T@y); return r@r/(len(y)-B.shape[1])
if __name__=='__main__':
    ids=[i for i in pd.read_csv(W.D+'sampleA.csv').GaiaEDR3 if os.path.exists(W.D+'ea/%d.npz'%i)]; Ss=[W.load(i) for i in ids]; k=[len(S['t'])>=25 for S in Ss]; ids=[i for i,q in zip(ids,k) if q]; Ss=[S for S,q in zip(Ss,k) if q]
    TT,F=get(ids,Ss); np.savez(W.D+'template.npz',T0=TT[0],T1=TT[1]); nu=np.array([S['nu'] for S in Ss]); g=np.array([S['g'] for S in Ss]); c0=np.array([chi(S) for S in Ss])
    for q,(i,S) in enumerate(zip(ids,Ss)): attach(S,F[i],TT[1-q%2])
    c1=np.array([chi(S,T=True) for S in Ss])
    for lo,hi in((1.4,1.6),(1.6,1.68),(1.68,1.75),(1.75,1.9)):
        for gl,gh in((8,13),(13,14),(14,16)):
            m=(nu>lo)&(nu<=hi)&(g>gl)&(g<=gh); 
            if m.sum()>4: print('nu %.2f-%.2f G %d-%d n %d: chi2/dof median %.2f -> %.2f; share below 1.5: %.2f -> %.2f'%(lo,hi,gl,gh,m.sum(),np.median(c0[m]),np.median(c1[m]),(c0[m]<1.5).mean(),(c1[m]<1.5).mean()))
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; t=np.linspace(-2.7,2.55,600); plt.figure(figsize=(8,3.6))
    for h,ls in((0,'-'),(1,'--')):
        for f,c in((0,'C0'),(1,'C3')): plt.plot(t+2017.5,design(t,np.full(600,f))@TT[h]*1000,ls+c,c=c,label='telescope %d, half %d'%(f,h)) if False else plt.plot(t+2017.5,design(t,np.full(600,f))@TT[h]*1000,ls=ls,c=c,label='telescope %d, half %d'%(f,h))
    plt.legend(fontsize=7); plt.ylabel('offset (micro-arcsec)'); plt.title('Hot white dwarfs: offset by telescope and time'); plt.tight_layout(); plt.savefig('../plots/telescope_offset.png',dpi=100)
