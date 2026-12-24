"""Independent check of the first run: own program, nothing imported from first_run.
Renewal model per star: inverse Gaussian (Brownian passage time, mean mu, aperiodicity al) or Weibull; ln al_j ~ N(m,tau) over stars, grids for all four."""
import numpy as np, sys, math
from math import comb
NOW=2026.98; yr=365.25
# own dates (JD of Schaefer 2010 Table 2, or calendar), years
J=lambda *a:[2000+(x-2451544.5)/yr for x in a]
TP=J(2411547,2415880,2422425,2431418,2439506)+[2011.283]
RS=J(2414442,2417577,2427297,2431786,2436399,2439791,2446094,2453779)+[2021.60]
V3=J(2437818,2448009)+[2019.656]
d=lambda e:list(np.diff(e))
US=[10.82,8.93,10.38,7.89,11.79,10.92,12.35]; USend=[1917.2,1945.4,1979.5,1987.4,1999.15,2010.08,2022.43]
M12=[2008.98,2009.918,2010.88,2011.807,2012.797,2013.904,2014.753,2015.656,2016.946,2017.999,2018.848,2019.848,2020.829,2021.869,2022.919,2023.927,2024.948,2025.912]
M17=[2012.027,2014.462,2017.082,2019.723,2022.174,2024.598]; LM=[2010.888,2016.055,2020.347,2024.584]
E={'TPyx':(d(TP),TP[1:]),'RSOph':(d(RS),RS[1:]),'USco':(US,USend),'V3890':(d(V3),V3[1:]),'M12a':(d(M12),M12[1:]),'M17e':(d(M17),M17[1:]),'LMC':(d(LM),LM[1:])}
GAL=['TPyx','RSOph','USco','V3890']
AL=np.exp(np.linspace(math.log(.015),math.log(1.6),50)); LM_=np.linspace(-.9,.9,181)   # ln mu relative to mean of the star
from scipy.stats import norm
def ig_pdf(t,mu,al): return np.sqrt(mu/(2*np.pi*al**2*t**3))*np.exp(-(t-mu)**2/(2*mu*al**2*t))
def ig_sf(t,mu,al):
    a=1/al; u1=(np.sqrt(t/mu)-np.sqrt(mu/t))*a; u2=(np.sqrt(t/mu)+np.sqrt(mu/t))*a
    return np.clip(norm.sf(u1)-np.exp(np.minimum(2*a*a+norm.logcdf(-u2),50)),0,1)
from scipy.special import gamma as G
def shape(al): return np.clip(al**-1.086,.4,90)
def wb_pdf(t,mu,al): k=shape(al); l=mu/G(1+1/k); return k/l*(t/l)**(k-1)*np.exp(-(t/l)**k)
def wb_sf(t,mu,al): k=shape(al); l=mu/G(1+1/k); return np.exp(-(t/l)**k)
def like(iv,pdf,extra=None):
    iv=np.array(iv,float); c=np.log(iv).mean(); MU=np.exp(c+LM_)[:,None]; A=AL[None,:]
    L=np.zeros((len(LM_),len(AL)))
    for t in iv: L=L+np.log(pdf(t,MU,A)+1e-300)
    if extra: n,t=extra; L=L+np.log(pdf(t,n*MU,A/np.sqrt(n))+1e-300)
    return MU,A,L
def pop(others,pdf):
    """posterior predictive prior on ln al from other stars"""
    m=np.linspace(math.log(.03),math.log(.9),36); tau=np.linspace(.05,1.6,24); la=np.log(AL); H=np.zeros((36,24)); P=np.exp(-(la[None,None,:]-m[:,None,None])**2/2/tau[None,:,None]**2); P/=P.sum(2,keepdims=True)
    for o in others:
        if len(o)<2: continue
        _,_,L=like(o,pdf); l=np.exp(L-L.max()).sum(0); H=H+np.log((P*l).sum(2)+1e-300)
    w=np.exp(H-H.max()); w/=w.sum(); return (w[:,:,None]*P).sum((0,1))
class Next:
    def __init__(s,own,others,mod='ig',extra=None):
        s.pdf_,s.sf_=(ig_pdf,ig_sf) if mod=='ig' else (wb_pdf,wb_sf); pr=pop(others,s.pdf_); s.MU,s.A,L=like(own,s.pdf_,extra); W=np.exp(L-L.max())*pr; s.W=W/W.sum()
    def sf(s,t): return float((s.W*s.sf_(t,s.MU,s.A)).sum())
    def pdf(s,t): return float((s.W*s.pdf_(t,s.MU,s.A)).sum())
def known(k,when): return [x for x,e in zip(*E[k]) if e<when] if not(k=='M17e' and when<2024.7) else [x for x,e in zip(*E[k]) if e<when][2:]
def wq(z,w,q=.683): o=np.argsort(z,kind='stable'); c=np.cumsum(w[o])/w.sum(); return z[o][min(np.searchsorted(c,q-1e-9),len(z)-1)]
# forecasts: star, case, who, author key, issue, last, centre, err, outcome(None silent), printed as a dated forecast with this error?
F=[('T','Tn','S19','S',2019.45,1946.107,2023.6,1.,None,1),('T','Tn','L20','L',2020.73,1946.107,2026,3.,None,1),('T','Tn','S23a','S',2023.18,1946.107,2025.5,1.3,None,1),('T','Tn','S23b','S',2023.5,1946.107,2024.4,.3,None,1),
('T','Tn','L26','L',2026.06,1946.107,2026,10,None,0),('T','Tn','Sello','Se',2026.51,1946.107,2027.1545,.09,None,1),('T','Tn','Pei','P',2026.53,1946.107,2025.967,1.53,None,0),('T','Tn','Aydi','A',2026.68,1946.107,2026.1,12,None,0),
('USco','U10','S05','S',2004.95,1999.153,2009.3,1.,2010.077,1),('USco','U22','S10','S',2010.29,2010.077,2020,2.,2022.43,1),('USco','U22','S19','S',2019.45,2010.077,2020,.7,2022.43,1),('TPyx','P11','S05','S',2004.95,1967.04,2052,3.,2011.283,1),
('RSOph','R21','S19','S',2019.45,2006.118,2021,6.,2021.6,1),('M12a','M15','H15','H',2015.645,2014.753,2015.737,.055,2015.656,1),('M12a','M16','D16','H',2016.57,2015.656,2016.71,.083,2016.946,1),
('M17e','E24','Sh22','Sh',2022.87,2022.174,2024.749,.0575,2024.598,1),('M17e','E27','Sh24','Sh',2024.77,2024.598,2027.2,.085,None,1)]
W_=[('T','Tn','K46','K',1946.3,1946.107,2026,2028,None),('T','Tn','L20w','L',2020.73,1946.107,2023.73,2026.73,None),('T','Tn','St25','St',2025.12,1946.107,2025.,2027.,None),('T','Tn','BG26','B',2026.82,1946.107,2027.15,2027.41,None),('TPyx','P11','S10','S',2009.95,1967.04,3009,1e6,2011.283),('M12a','M15','H15a','H',2015.31,2014.753,2015.75,2016.,2015.656)]
def summ(F,lab,boot=True):
    z=np.array([abs(f[8]-f[6])/f[7] if f[8] else max(0,(NOW-f[6])/f[7]) for f in F]); sil=np.array([f[8] is None for f in F]); cs=[f[1] for f in F]; U=sorted(set(cs)); w=np.array([1/cs.count(c) for c in cs])
    ins=(w*(z<=1)*~sil).sum()/w.sum(); opn=(w*(z<=1)*sil).sum()/w.sum(); K=wq(z,w); r=np.random.default_rng(4); ks=[]
    for _ in range(4000 if boot else 0):
        c=np.bincount(r.integers(len(U),size=len(U)),minlength=len(U)); ww=w*np.array([c[U.index(k)] for k in cs]); ks.append(wq(z[ww>0],ww[ww>0]))
    print('%-46s n %2d cases %d | K %.2f (%s) | inside 1: hit %.2f + still open %.2f, outside %.2f'%(lab,len(F),len(U),K,'%.2f-%.2f'%tuple(np.percentile(ks,[2.5,97.5])) if boot else '',ins,opn,1-ins-opn))
if sys.argv[1]=='score':
    summ(F,'first list'); nh=[f for f in F if f[1]!='E27' and f[2]!='Sello']; summ(nh,'without the two whose date is still ahead'); P=[f for f in nh if f[9]]; summ(P,'and without 3 widths that are no dated forecast'); fin=[f for f in F if f[8]]; summ(fin,'finished cases only')
    for a in ('S','H','Sh','L'): summ([f for f in P if f[3]!=a],'  clean list without one group of authors (%d)'%dict(S=1,H=2,Sh=3,L=4)[a])
    summ([f for f in fin if f[3]!='S'],'  finished, without one group of authors (1)')
    for c in ('Tn','U22','P11','U10','R21','M15','M16','E24'): summ([f for f in P if f[1]!=c],'  clean list without case '+c)
    alt=[tuple(list(f[:8])+[2016.78,1]) if f[2]=='S10' and f[0]=='USco' else f for f in P]; alt=[('USco','U16')+f[2:] if f[2]=='S10' and f[0]=='USco' else f for f in alt]; summ(alt,'U Sco with an eruption in 2016.78 taken as real')
    b=lambda n,k,p:sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1)); print('finished: 7 cases, 2 inside one error: chance %.3f; 3 or more of 7 beyond two errors: %.4f'%(b(7,2,.683),1-b(7,2,.0455)))
if sys.argv[1]=='bits':
    memo={}
    def run(mod,eps,verbose=False,drop=()):
        cl={}
        for f in F+W_:
            if (f[2],f[1]) in drop: continue
            s,c,_,_,t0,l=f[:6]; key=(s,t0,mod)
            if key not in memo:
                own=[79.74] if s=='T' else known(s,t0); memo[key]=Next(own,[known(k,t0) for k in E if k!=s],mod)
            N=memo[key]; s0=N.sf(t0-l); out=f[8]; t=out or NOW; b=(N.pdf(t-l) if out else N.sf(t-l))/s0
            if len(f)==10:
                up=norm.sf((t0-f[6])/f[7]); p=(norm.pdf((t-f[6])/f[7])/f[7] if out else norm.sf((t-f[6])/f[7]))/up
            else: a=max(f[6],t0); p=(float(a<=t<=f[7])/(f[7]-a) if out else min(1,max(0,(f[7]-t)/(f[7]-a))))
            cl.setdefault(c,[]).append((f[3],math.log2(((1-eps)*p+eps*b)/b),f[2]))
        return cl
    tot=lambda cl:sum(np.mean([x[1] for x in v]) for v in cl.values())
    for mod in ('ig','wb'):
        cl=run(mod,.05); print(mod,'eps .05 sum %.2f'%tot(cl),{k:round(float(np.mean([x[1] for x in v])),2) for k,v in cl.items()}, '| eps .01 %.1f, .10 %.1f, .20 %.1f'%tuple(tot(run(mod,e)) for e in (.01,.1,.2)))
        dr=(('St25','Tn'),('S10','P11'),('H15a','M15'),('L26','Tn'),('Pei','Tn'),('Aydi','Tn')); print('   without quoted window, T Pyx far window, season word, 3 widths: %.2f'%tot(run(mod,.05,drop=dr)))
        for a in ('S','H','Sh'): c2={k:[x for x in v if x[0]!=a] for k,v in cl.items()}; c2={k:v for k,v in c2.items() if v}; print('   without one group of authors',dict(S=1,H=2,Sh=3)[a],'sum %.2f over %d'%(tot(c2),len(c2)))
        for c in ('P11','Tn','U22'): print('   without case',c,'%.2f'%tot({k:v for k,v in cl.items() if k!=c}),end='')
        print()
if sys.argv[1]=='table':
    t0=1946.107; T=[2027.5,2028,2029,2030,2031,2032]
    for mod in ('ig','wb'):
        for lab,ks in (('all novae',list(E)),('Galactic',GAL)):
            O=[E[k][0] for k in ks]; M={'A':Next([79.74],O,mod),'B':Next([79.74,78.39],O,mod),'C':Next([79.74,78.39],O,mod,extra=(7,570.08))}; s={k:m.sf(NOW-t0) for k,m in M.items()}; q=dict(A=.5,B=.25,C=.25); tt=sum(q[k]*s[k] for k in q)
            Fk=lambda k,t:1-M[k].sf(t-t0)/s[k]; mix=lambda t:sum(q[k]*s[k]/tt*Fk(k,t) for k in q)
            for k in 'ABC': print(mod,'%-9s'%lab,k,'silent till now %.2f |'%s[k],' '.join('%.3f'%Fk(k,t) for t in T))
            print(mod,'%-9s'%lab,'mix',' '*20,' '.join('%.3f'%mix(t) for t in T),'| 8 Feb+-8d %.4f, 2027.1545+-.09 %.4f, late Feb-May %.4f, any of the three %.4f'%tuple(mix(b)-mix(a) for a,b in ((2027.082,2027.126),(2027.0645,2027.2445),(2027.15,2027.41),(2027.0645,2027.41))))
    # no model: next interval divided by the one before, every star weight one, smoothed
    for lab,ks in (('all novae',list(E)),('Galactic',GAL)):
        R=[];w=[]
        for k in ks:
            v=E[k][0]; v=v if k!='USco' else None
            r=[math.log(b/a) for a,b in zip(v[:-1],v[1:])] if v else [math.log(x) for x in (10.38/10.38,7.89/10.38,11.79/7.89,10.92/11.79,12.35/10.92)][1:]
            R+=r; w+=[1/len(r)]*len(r)
        R=np.array(R);w=np.array(w); R=np.concatenate([R,-R]); w=np.concatenate([w,w]); h=1.06*math.sqrt((w*R*R).sum()/w.sum())*(len(R)/2)**-.2*.6
        S=lambda t:(w*norm.sf((math.log((t-t0)/79.74)-R)/h)).sum()/w.sum(); print('ratio of successive intervals',lab,'n',len(R)//2,'smoothing %.3f'%h,'silent %.2f |'%S(NOW),' '.join('%.3f'%(1-S(t)/S(NOW)) for t in T))
if sys.argv[1]=='orbit':
    D=2431860-2402735
    for P,e,s in ((227.5687,.0099,'Fekel 2000'),(227.5494,.0049,'Hinkle 2025 circular'),(227.6043,0,'Schaefer 2025 after 1946'),(227.4586,0,'before 1946')):
        n=D/P; dd=abs((n+.5)%1-.5); sg=n*e/P; print('%-26s P %.4f cycles %.3f off by %.4f (error %.4f) = %.1f d, chance %.3f, after 8 looks %.3f, after 2 looks %.3f'%(s,P,n,dd,sg,dd*P,2*dd,1-(1-2*dd)**8,1-(1-2*dd)**2))
    a=2402734.5
    for P in (227.5687,227.5494,227.6043):
        print('P',P,'128 cycles after 1946 plus k:',[(k,round(2000+(2431860+k*P-2451544.5)/yr,3)) for k in (127,128,129,130,131)])
