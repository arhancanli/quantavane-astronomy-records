# Forecast, final form: two detectors, frequentist UL90. 'rival' = phase and time peak per their text: independent phase in H1 and L1; 'ours' = coherent H1+L1, likelihood, narrow delay
import json,sys,numpy as np
from scipy.special import i0e
H=__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__))))+'/'; rng=np.random.default_rng(11)
J=json.load(open(H+'data/forecast_rho.json')); S=np.load(H+'data/forecast_spec.npz'); R={r['name']:r for r in J['rows']}; riv=J['riv']; N=int(sys.argv[1])
names=sorted(riv,key=lambda n:-riv[n][0]); ri=np.array([riv[n][0] for n in names]); re=np.array([riv[n][1] for n in names]); rat=np.median([R[n]['intR']/riv[n][0] for n in names if n in R]); rc=np.array([R[n]['intR'] if n in R else riv[n][0]*rat for n in names])
def go(label,rho,win,jit,A,a1,pr,key='intB',nev=66,cl=.9,phys=None):
    V={k:np.zeros((len(A)+1,N)) for k in ('rival','ours')}; nt=2048
    for n,r0 in list(zip(names,rho))[:nev]:
        s=S[(n if n in R else 'GW231226_101520')+'|'+key][::4]; s=s/s.sum(); dt=R[n]['dt'] if n in R else .32; fr=np.arange(len(s))/2.; k=np.arange(int((1-win)*dt*1024),int((1+win)*dt*1024)+1); g=np.sqrt(.5)
        for ia,a in enumerate(np.r_[0,A]):
            t=dt*(1+rng.uniform(-jit,jit,N)); ph=rng.uniform(0,2*np.pi,N); sg=a*r0*g*s*np.exp(-2j*np.pi*fr*t[:,None]+1j*ph[:,None]) if a>0 else 0
            z=[np.fft.ifft((rng.standard_normal((N,len(s)))+1j*rng.standard_normal((N,len(s))))*np.sqrt(s)+sg,nt,axis=1)[:,k]*nt for _ in (0,1)]
            V['rival'][ia]+=r0**2*(np.abs(z[0])**2+np.abs(z[1])**2).max(1); q=np.abs(z[0]+z[1])*g; x=a1*r0*q; V['ours'][ia]+=np.log(np.mean(i0e(x)*np.exp(x-(a1*r0)**2/2),1))
    for k,v in V.items():
        def UL(o): e=np.maximum.accumulate(np.r_[0,(v[1:]>o).mean(1)]); return np.interp(cl,e,np.r_[0,A]) if e.max()>=cl else np.inf
        u=np.array([UL(o) for o in v[0]]); q=np.percentile(u,[16,50,84]); print('%-46s %-6s expected UL%d %.3f (68%%: %.3f-%.3f) print %.3f ratio %.2f P(below print) %.2f%s'%(label,k,100*cl,q[1],q[0],q[2],pr,pr/q[1],np.mean(u<pr),'' if phys is None else ' P(UL<%.3g) %.2f'%(phys,np.mean(u<phys))),flush=True)
        if phys: ia=np.argmin(abs(A-phys)); print('      if A=%.3g were true: median p-value of the search %.3f'%(A[ia],np.mean(v[0]>np.median(v[ia+1]))))
A=np.r_[.03,.05,.065,.08,.1,.12,.14,.16,.18,.2,.24,.3]; B=np.r_[.3,.6,.8,1,1.2,1.4,1.6,1.8,2,2.4,3]; C=np.r_[.015,.025,.035,.045,.055,.065,.08,.1,.13]
go('interior 15 loudest, window 16% (theirs 0.149)',ri,.16,.03,A,.1,.183,nev=15); go('interior 66, window 16% (theirs 0.157)',ri,.16,.03,A,.1,.183); go('exterior 66, window 16% (theirs 1.80)',re,.16,.03,B,1.2,1.86,phys=1.)
go('interior 66, window 4%',ri,.04,.03,A,.1,.183,phys=.08); go('exterior 66, window 4%',re,.04,.03,B,1.2,1.86,phys=1.)
go('constant R 66, Planck depth, window 4%',rc,.04,.03,C,.05,.06,key='intR'); go('constant R GW250114 only, window 4%',rc,.04,.03,C,.05,.06,key='intR',nev=1)
print('RESULT done N',N)
