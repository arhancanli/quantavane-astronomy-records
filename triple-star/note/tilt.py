"""Does the unchanged shape of the pair's eclipse limit the tilt? Own check of referee point M1: precession of the inner orbit by the standard quadrupole formula, applied to the stored chains; |cos i| per epoch from referee1."""
import sys,os; os.chdir('.'); sys.path.insert(0,'code'); import numpy as np, joint as J
EP=np.array([1650,2350,3080,3850,4100.]); CI=np.array([.033,.045,.046,.037,.051]); SI=np.array([.012,.006,.007,.011,.008]); T0=3600.
def evolve(d,t,cin,dOm,t0=T0):
    s=np.sqrt(1-cin**2); n1=np.array([s*np.sin(dOm),-s*np.cos(dOm),cin]); ci=d['cosi']; n2=np.array([0,-np.sqrt(1-ci**2),ci]); MA,MB,MC=d['MA'],d['MB'],d['MC']; m=MA+MB; M=m+MC
    G1=MA*MB/m*np.sqrt(m*d['ai']); G2=m*MC/M*np.sqrt(M*d['ao']*(1-d['ec']**2)); C=G1*n1+G2*n2; Cn=np.linalg.norm(C); k=C/Cn; cm=n1@n2
    Pn=4/3*(M/MC)*d['P']**2/J.Pi*(1-d['ec']**2)**1.5*G2/Cn/cm; out=[]
    for x in np.atleast_1d(t): a=-2*np.pi*(x-t0)/Pn; v=n1*np.cos(a)+np.cross(k,n1)*np.sin(a)+k*(k@n1)*(1-np.cos(a)); out.append((v[2],np.arctan2(v[0],-v[1])))
    return np.array(out),np.degrees(np.arccos(np.clip(cm,-1,1))),Pn/365.25
if __name__=='__main__':
    d=dict(cosi=.021,MA=1.45,MB=.32,MC=.68,P=77.6132,ec=0.,ai=8.9,ao=103.); o,tl,Pn=evolve(d,[3094.5-1460,3094.5-740,3094.5,3094.5+760,3094.5+1033],.04,.118,3094.5); print('check against the three-body run (0.112 ... -0.021): cos i',np.round(o[:,0],3),'tilt %.1f'%tl,'turn %.0f yr'%Pn)
    rng=np.random.default_rng(5)
    for f in ('1','1cut','1ld','1lin','all'):
        X=np.concatenate([(lambda C:C[len(C)//3:].reshape(-1,15))(np.load(f'data/chain_{g}.npz')['C']) for g in (('1','1cut','1ld','1lin') if f=='all' else (f,))]); chi=[];tl=[]
        for q in X[::(4 if f=='all' else 1)]:
            d=J.setup(q); o,t,_=evolve(d,EP,d['cin'],d['dOm']); chi.append((((np.abs(o[:,0])-CI)/SI)**2).sum()); tl.append(t)
        X=X[::(4 if f=='all' else 1)]; chi=np.array(chi); tl=np.array(tl); w=np.exp(-.5*(chi-chi.min())); w/=w.sum(); ne=1/(w**2).sum(); k=rng.choice(len(X),300,p=w); R=[]
        for i in k:
            d=J.setup(X[i]); r=[]
            for t0 in (4413.77,4491.68):
                (c,om),=evolve(d,t0,d['cin'],d['dOm'])[0]; d2=dict(d,cin=c,dOm=om); t=np.arange(t0-.6,t0+.6,.004); F=J.flux(d2,t,1); r+=[-100*F.min(),t[F.argmin()]]
            R.append(r+[tl[i],np.sign(X[i][10])])
        R=np.array(R); q=lambda v:np.round(np.percentile(v,[2.5,16,50,84,97.5]),3).tolist(); print(f'== {f}: samples {len(X)} effective {ne:.0f} best chi2 {chi.min():.1f} (5 epochs); tilt',np.round(np.percentile(R[:,4],[2.5,50,97.5]),1).tolist(),'| Jan depth',q(R[:,0]),'time',q(R[:,1]),'| Mar depth',q(R[:,2]),'time',q(R[:,3]),'| share cin<0 %.2f'%np.mean(R[:,5]<0))
