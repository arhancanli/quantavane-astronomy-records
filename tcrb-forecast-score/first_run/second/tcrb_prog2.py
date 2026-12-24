"""T CrB forecasts, SECOND program, written separately: nothing imported from code/, own list of dates and forecasts,
Markov chain sampling (Gibbs for each star's mean and scatter, Metropolis for the law over stars) instead of integration."""
import numpy as np, math, sys
rng=np.random.default_rng(20261224); NOW=2026.98
# days of eruption (modified Julian days or calendar), own transcription; intervals in years of 365.25 d
I={'TPyx':[(15880-11547)/365.25,(22425-15880)/365.25,(31418-22425)/365.25,(39506-31418)/365.25,(55665.8-39506)/365.25],
'RSOph':[3135/365.25,9720/365.25,4489/365.25,4613/365.25,3392/365.25,6303/365.25,7685/365.25,(59435-53779)/365.25],
'USco':[3951/365.25,3263/365.25,3791/365.25,2881/365.25,4306/365.25,(55224.9-51235)/365.25,(59736.7-55224.9)/365.25],
'V3890':[10191/365.25,(58723.4-48009)/365.25],
'M12a':[x/365.25 for x in (342,352,337.5,362.2,403.5,309.8,329.6,471.7,384.3,310.1,364.9,358.9,379.7,383.3,367.8,373.7,351.9)],
'M17e':[x/365.25 for x in (56826.46-55936.1,57784.4-56826.46,58748.64-57784.4,59643.59-58748.64,60528.85-59643.59)],
'LMC':[1886.2/365.25,1564.5/365.25,1551.6/365.25]}
START={'TPyx':1890.5,'RSOph':1898.42,'USco':1906.36,'V3890':1962.42,'M12a':2008.98,'M17e':2012.03,'LMC':2010.89}
ENDS={'TPyx':[1902.4,1920.3,1944.9,1967.0,2011.3],'RSOph':[1907.0,1933.6,1945.9,1958.5,1967.8,1985.1,2006.1,2021.6],'USco':[1917.2,1945.4,1979.5,1987.4,1999.2,2010.08,2022.43],'V3890':[1990.3,2019.7],
'M12a':[2009.92,2015.6,2015.6,2012.8,2013.9,2014.75,2015.66,2016.95,2018.0,2018.85,2019.85,2020.83,2021.87,2022.92,2023.93,2024.95,2025.91],'M17e':[2024.7,2024.7,2019.72,2022.18,2024.6],'LMC':[2016.05,2020.35,2024.58]}
def known(s,when):
    v=[x for x,e in zip(I[s],ENDS[s]) if e<when]
    if s=='M12a' and when<2015.6: v=[I[s][0],(352+337.5)/365.25]+[x for x,e in zip(I[s][3:],ENDS[s][3:]) if e<when]; v=[v[0]]+v[2:]  # 2010 eruption not yet known: that double interval is not clean
    if s=='M17e' and when<2024.7: v=[x for x,e in zip(I[s],ENDS[s]) if e<when and e!=2024.7]
    return v
def chain(data,weights=None,n=16000,burn=2000,first=0):
    """data: list of arrays of ln intervals; star 'first' is the one predicted. returns draws (mean, scatter) of that star's next interval"""
    Y=[np.asarray(y,float) for y in data]; W=[np.ones(len(y)) for y in Y]
    if weights is not None: W[first]=np.asarray(weights,float)
    J=len(Y); m=np.array([(w*y).sum()/w.sum() for y,w in zip(Y,W)]); s2=np.full(J,.04); nu,s0=5.,.15; out=[]
    lgs=lambda nu,s0,s2: J*(nu/2*math.log(nu*s0*s0/2)-math.lgamma(nu/2))-(nu/2+1)*np.log(s2).sum()-nu*s0*s0/2*(1/s2).sum()
    for k in range(n+burn):
        for j in range(J):
            S=(W[j]*(Y[j]-m[j])**2).sum(); s2[j]=(nu*s0*s0+S)/2/rng.gamma((nu+len(Y[j]))/2)
            m[j]=(W[j]*Y[j]).sum()/W[j].sum()+rng.normal()*math.sqrt(s2[j]/W[j].sum())
        for _ in range(3):
            a,b=math.log(nu)+rng.normal()*.6,math.log(s0)+rng.normal()*.35
            if 0<=a<=math.log(60) and math.log(.02)<=b<=math.log(1.5) and math.log(rng.random())<lgs(math.exp(a),math.exp(b),s2)-lgs(nu,s0,s2): nu,s0=math.exp(a),math.exp(b)
        if k>=burn: out.append((m[first],math.sqrt(s2[first])))
    return np.array(out)
Phi=lambda x:.5*np.vectorize(math.erfc)(np.asarray(x)/math.sqrt(2))   # upper tail
def surv(ch,T): return Phi((math.log(T)-ch[:,0])/ch[:,1]).mean()
def dens(ch,T): z=(math.log(T)-ch[:,0])/ch[:,1]; return (np.exp(-z*z/2)/ch[:,1]).mean()/math.sqrt(2*math.pi)/T
if sys.argv[1]=='table':
    oth=[np.log(v) for v in I.values()]; a,b,c=79.74,78.39,81.44; T=NOW-1946.107; res={}
    for k,(y,w) in {'A':([a],None),'B':([a,b],None),'C':([a,b,c],[1,1,7])}.items(): res[k]=chain([np.log(y)]+oth,w,n=30000)
    S={k:surv(v,T) for k,v in res.items()}; q=dict(A=.5,B=.25,C=.25); tot=sum(q[k]*S[k] for k in q); print('silence',{k:round(float(v),3) for k,v in S.items()})
    F=lambda k,t:1-surv(res[k],t-1946.107)/S[k]
    for t in (2027.5,2028,2028.5,2029,2029.5,2030,2030.5,2031,2031.5,2032): r={k:F(k,t) for k in q}; print('until %.1f  A %.3f B %.3f C %.3f mix %.3f'%(t,r['A'],r['B'],r['C'],sum(q[k]*S[k]/tot*r[k] for k in q)))
if sys.argv[1]=='scores':
    # star, last eruption, issue, centre, error or window, outcome, case
    N=None; F=[('T',1946.107,2019.45,2023.6,1.,N,'Tn'),('T',1946.107,2020.73,2026,3.,N,'Tn'),('T',1946.107,2023.18,2025.5,1.3,N,'Tn'),('T',1946.107,2023.5,2024.4,.3,N,'Tn'),('T',1946.107,2026.06,2026,10.,N,'Tn'),('T',1946.107,2026.51,2027.1545,.09,N,'Tn'),('T',1946.107,2026.53,2025.967,1.53,N,'Tn'),('T',1946.107,2026.68,2026.1,12.,N,'Tn'),
    ('USco',1999.15,2004.95,2009.3,1.,2010.077,'U10'),('USco',2010.077,2010.29,2020,2.,2022.43,'U22'),('USco',2010.077,2019.45,2020,.7,2022.43,'U22'),('TPyx',1967.04,2004.95,2052,3.,2011.283,'P'),('RSOph',2006.118,2019.45,2021,6.,2021.60,'R'),
    ('M12a',2014.753,2015.645,2015.737,.055,2015.656,'M15'),('M12a',2015.656,2016.57,2016.71,.083,2016.946,'M16'),('M17e',2022.18,2022.87,2024.749,.0575,2024.598,'E24'),('M17e',2024.598,2024.77,2027.2,.085,N,'En')]
    G=[('T',1946.107,1946.3,2026,2028,N,'Tn'),('T',1946.107,2020.73,2023.73,2026.73,N,'Tn'),('T',1946.107,2025.12,2025.12,2027,N,'Tn'),('T',1946.107,2026.82,2027.15,2027.41,N,'Tn'),('TPyx',1967.04,2009.95,3009,1e6,2011.283,'P'),('M12a',2014.753,2015.31,2015.75,2016.,2015.656,'M15')]
    z=np.array([abs(f[5]-f[3])/f[4] if f[5] else max(0,(NOW-f[3])/f[4]) for f in F]); nc={k:sum(f[6]==k for f in F) for k in {f[6] for f in F}}; w=np.array([1/nc[f[6]] for f in F]); w/=w.sum()
    o=np.argsort(z); K=z[o][np.nonzero(np.cumsum(w[o])>=.683-1e-9)[0][0]]; ks=[]; cs=list(nc)
    for _ in range(10000):
        c=np.bincount(rng.integers(len(cs),size=len(cs)),minlength=len(cs)); ww=w*np.array([c[cs.index(f[6])] for f in F]); ww/=ww.sum(); ks.append(z[o][np.nonzero(np.cumsum(ww[o])>=.683-1e-9)[0][0]])
    print('K %.2f 95%% %.2f to %.2f; inside 1: %.2f, inside 2: %.2f'%(K,*np.percentile(ks,[2.5,97.5]),w[z<=1].sum(),w[z<=2].sum()))
    memo={}; bits={}
    for f in F+G:
        s,l,t0=f[0],f[1],f[2]; key=(s,t0)
        if key not in memo:
            own=[79.74] if s=='T' else known(s,t0); memo[key]=chain([np.log(own)]+[np.log(v) for v in (known(x,t0) for x in I if x!=s) if len(v)>1],n=5000,burn=800)
        ch=memo[key]; s0=surv(ch,t0-l); t=f[5] or NOW; b=(dens(ch,t-l) if f[5] else surv(ch,t-l))/s0
        if f in F:
            up=.5*math.erfc((t0-f[3])/f[4]/math.sqrt(2)); p=(math.exp(-((t-f[3])/f[4])**2/2)/f[4]/math.sqrt(2*math.pi) if f[5] else .5*math.erfc((t-f[3])/f[4]/math.sqrt(2)))/up
        else: L=f[4]-f[3]; p=(float(f[3]<=t<=f[4])/L if f[5] else min(1,max(0,(f[4]-t)/L)))
        bits.setdefault(f[6],[]).append(math.log2((.95*p+.05*b)/b))
    m={k:round(float(np.mean(v)),2) for k,v in bits.items()}; print('bits',m,'sum %.2f'%sum(np.mean(v) for v in bits.values()))
