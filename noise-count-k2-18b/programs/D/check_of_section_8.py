"""Program D: a check of Section 8 (second MIRI visit to TOI-270 d). Shares no code with programs A, B, C.
Isothermal H2/He atmosphere, slant depth from tau = A P + B P^2 (0.561 level), opaque floor smoothed with E1, patchy cloud, free level (flat prior).
python -I check_of_section_8.py K seed   (K: number of artificial visits, 10000 in the paper)"""
import sys,csv,time,numpy as np
from scipy.special import wofz,exp1
from scipy.stats import qmc
import os; B=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; K,seed=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(seed)
print('START',K,seed,time.ctime(),flush=True)
R=[r for r in csv.DictReader(open(B+'tables/spectra.csv')) if r['planet']=='TOI-270d' and r['used']=='1']
S=[np.array([[float(r[k]) for k in('wavelength_um','half_width_um','depth_ppm','error_ppm')] for r in R if r['reduction']==q]) for q in('JExoRES','JexoPipe')]
n=len(S[0]); assert n==len(S[1])==26 and np.allclose(S[0][:,0],S[1][:,0],atol=.02)
# --- cross sections, own line sum: Voigt of mean width at 0.03 bar, 296 K
dv=.004; g=np.arange(860,1900,dv)
def lines(fs):
    s={}
    for f in fs:
        for l in open(B+'programs/data/hitran/'+f):
            if len(l)<60: continue
            v=float(l[3:15])
            if 855<v<1905: s[(l[2],l[3:15],l[15:25])]=(v,float(l[15:25]),float(l[35:40]))
    return np.array(list(s.values()))
def xs(fs,mass,p=.03):
    a=lines(fs); h=np.zeros(len(g)); i=np.rint((a[:,0]-g[0])/dv).astype(int); ok=(i>=0)&(i<len(g)); np.add.at(h,i[ok],a[ok,1]); gam=np.average(a[:,2],weights=a[:,1])*p; sD=1300*np.sqrt(1.380649e-23*296/(mass*1.66054e-27))/2.998e8
    x=np.fft.fftfreq(len(g),1/(len(g)*dv)); k=wofz((x+1j*gam)/(sD*2**.5)).real/(sD*(2*np.pi)**.5); return np.maximum(np.fft.irfft(np.fft.rfft(h)*np.fft.rfft(k),len(g)),1e-30),len(a)
MW={'CH4':16.04,'CO2':44.01,'H2O':18.02}; base={}
for m,fs in(('CH4',['ch4_mir.par']),('CO2',['iso7.par']),('H2O',['iso1.par'])):
    base[m],c=xs(fs,MW[m]); print(m,'lines',c,'mean sigma %.2e'%base[m].mean(),flush=True)
def chart(cas):
    Y=[];on=False;H={}
    for l in open(B+f'programs/data/nist/{cas}.jdx',encoding='latin-1'):
        if l.startswith('##'): k,_,v=l[2:].partition('='); H[k]=v.strip(); on=k=='XYDATA'; continue
        if on: t=l.replace('-',' -').split(); Y+= [float(q) for q in t[1:]]
    y=np.array(Y)*float(H['YFACTOR']); x=float(H['FIRSTX'])+float(H['DELTAX'])*np.arange(len(y)); assert abs(x[-1]-float(H['LASTX']))<5,(cas,x[-1],H['LASTX'])
    y=y-np.percentile(y[(x>800)&(x<2500)],5); m=(x>860)&(x<1900); return 3e-19*np.maximum(np.interp(g,x,y)/y[m].max(),1e-4)
G3={'Isobutene':(chart(115117),56.1),'Methacrylonitrile':(chart(126987),67.1),'Benzonitrile':(chart(100470),103.1)}
# --- H2-H2 continuum near 300 K: smooth own table (the HITRAN file on disk is empty); tested with x3 and x1/3
CF=float(sys.argv[3]) if len(sys.argv)>3 else 1.; cia=CF*np.exp(np.interp(g,[860,1000,1200,1500,1900],np.log([5e-45,3e-45,1.6e-45,3e-46,5e-47])))
# --- 48 points per channel, each reduction's channels are the same to 0.005 um: use the first
ix=np.concatenate([np.rint((1e4/np.linspace(w-h,w+h,50)[1:-1]-g[0])/dv).astype(int) for w,h in S[0][:,:2]])
Rp,Mp,Rs=2.19*6.371e6,4.78*5.972e24,.38*6.957e8; gr=6.674e-11*Mp/Rp**2; kB=1.380649e-23; NM=4096
U=qmc.Sobol(8,seed=5).random(NM); TT=30+570*U[:,0]; lPc=-6+7*U[:,1]; ph=U[:,2]; lx=-12+11.7*U[:,3:7]
def models(x=None,mw=0):
    X=10**lx; X=X[:,:3] if x is None else X; tot=X.sum(1); X=X/np.maximum(tot,1)[:,None]; bg=1-X.sum(1); mu=2.3*bg+X[:,:3]@np.array([16.04,44.01,18.02])+(X[:,3]*mw if x is not None else 0)
    H=kB*TT/(mu*1.66054e-27*gr); sg=X[:,:3]@np.array([base[m][ix] for m in('CH4','CO2','H2O')])
    if x is not None: sg=sg+X[:,3:4]*x[ix][None,:]
    nd=1e5/(kB*TT)*1e-6; A=sg*(nd*np.sqrt(2*np.pi*Rp*H)*100)[:,None]; C=cia[ix][None,:]*((.85*bg*nd)**2*np.sqrt(np.pi*Rp*H)*100)[:,None]
    P=2*.561/(A+np.sqrt(A*A+4*.561*C)); f=lambda t:.5772+np.log(t)+exp1(t); Pc=10**lPc[:,None]
    y=ph[:,None]*(-np.log(Pc)+f(.561*Pc/P+1e-9))+(1-ph[:,None])*(-np.log(10.)+f(5.61/P+1e-9))
    return ((2*Rp*H/Rs**2)[:,None]*y*1e6).reshape(NM,n,-1).mean(2)
M={'none':models()}; M.update({k:models(*v) for k,v in G3.items()}); keep=(10**lx).sum(1)<1; print('models',{k:bool(np.isfinite(v).all()) for k,v in M.items()},'kept %.2f'%keep.mean(),flush=True)
class E:
    def __init__(s,m,e): s.w=1/e**2; m=m-(m@s.w/s.w.sum())[:,None]; s.c=(m*s.w).T; s.q=.5*(m*m*s.w).sum(1)
    def l(s,D): return (D-(D@s.w/s.w.sum())[:,None])@s.c-s.q
    def z(s,D):
        o=np.empty(len(D))
        for a in range(0,len(D),1000): l=s.l(D[a:a+1000])[:,keep]; t=l.max(1); o[a:a+1000]=t+np.log(np.exp(l-t[:,None]).mean(1))
        return o
def lnB(D,errs): return np.array([[q[k].z(d)-z0 for k in G3] for d,q,z0 in ((d,q,q['none'].z(d)) for d,q in zip(D,[{k:E(m,e) for k,m in M.items()} for e in errs]))])   # reduction, gas, K
e=[s[:,3] for s in S]; Y=[s[:,2] for s in S]; real=lnB([y[None,:] for y in Y],e)[:,:,0]; print('first visit ln B',list(G3),np.round(real,2).tolist(),'S',round(real.min(0).max(),2),flush=True)
d=Y[0]-Y[1]; v=e[0]**2+e[1]**2; d=d-(d/v).sum()/(1/v).sum(); rho=1-(d*d/v).sum()/(n-1); print('shared part of the noise %.3f'%rho,flush=True); pw=np.exp(real.mean(0)-real.mean(0).max()); pw/=pw.sum(); print('weights',np.round(pw,2))
NIR={'Isobutene':-4.84,'Methacrylonitrile':-4.96,'Benzonitrile':-5.01}
def post(k,r,size,nir=False):
    l=E(M[k],e[r]).l(Y[r][None,:])[0]; l=np.where(keep&((lx[:,3]<NIR.get(k,0))|(not nir)),l,-1e9); p=np.exp(l-l.max()); p/=p.sum(); i=rng.choice(NM,size,p=p); return M[k][i],i
W=csv.writer(open(f'sec8_S_{seed}_{CF:g}.csv','w')); W.writerow(['truth','case','S_two','S_one'])
def noise(case,errs):
    z=rng.standard_normal((3,K,n)); f=1.
    if case.startswith('corr'):
        p=float(case[4:])
        for j in range(1,n): z[:,:,j]=p*z[:,:,j-1]+np.sqrt(1-p*p)*z[:,:,j]
    if case=='x1.2': f=1.2
    o=[f*(np.sqrt(rho)*z[0]+np.sqrt(1-rho)*z[1+i])*errs[i] for i in(0,1)]; t=np.linspace(-1,1,n)
    if case=='slope': a=rng.standard_normal((K,1))*60; o=[q+a*t for q in o]          # a tilt of 60 ppm rms from middle to edge, same in both reductions
    if case=='step': a=rng.standard_normal((K,1))*50; b=(np.arange(n)[None,:]>=rng.integers(3,n-3,(K,1))); o=[q+a*b for q in o]   # a jump of 50 ppm rms at a random channel
    return o
for case in(('quoted',) if CF!=1 else ('quoted','gas within near-infrared limits','from second reduction','x1.2','corr0.15','corr0.30','slope','step','errors x0.6')):
    r=1 if case=='from second reduction' else 0; ee=[.6*x for x in e] if case=='errors x0.6' else e
    for truth in('noise','gas'):
        if truth=='noise': T,_=post('none',r,K); weak=np.nan
        else:
            T=np.empty((K,n)); q=rng.choice(3,K,p=pw); lg=np.empty(K)
            for j,k in enumerate(G3): c=q==j; T[c],i=post(k,r,c.sum(),case.startswith('gas within')); lg[c]=lx[i,3]
            weak=(lg<-7).mean()
        o=lnB([T+z for z in noise(case,ee)],ee); s=o.min(0).max(0); one=o[0].max(0); assert np.isfinite(s).all() and len(s)==K
        print('%-22s %-5s S>=2 %.4f  -0.2..2 %.3f  S<-0.2 %.3f | one reduction >=2 %.4f | median %.2f 99.73%% %.2f%s'%(case,truth,(s>=2).mean(),((s>=-.2)&(s<2)).mean(),(s<-.2).mean(),(one>=2).mean(),np.median(s),np.percentile(s,99.73),'' if truth=='noise' else ' | share with less than 1e-7 of the gas %.2f'%weak),flush=True)
        for u,w in zip(s,one): W.writerow([truth,case,'%.3f'%u,'%.3f'%w])
print('RESULT',time.ctime(),flush=True)
