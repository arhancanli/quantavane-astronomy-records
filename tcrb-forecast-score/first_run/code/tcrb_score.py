"""T CrB forecasts, first program: scores (RULE.md). usage: tcrb_score.py [check|scores|table|orbit|controls]"""
import sys,csv,json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from tcrb_base import *
TODAY=2026.98
D=load(); FAST=['M31N2008-12a','M31N2017-01e','LMC1968-12a']; GAL=['T Pyx','RS Oph','U Sco','V3890 Sgr']
def others(star,asof=9999,pop=None): return [clean(D,s,asof) for s in (pop or GAL+FAST) if s!=star]
def pred(star,asof=9999,pop=None,extra=None):
    own=clean(D,star,asof); w=None
    if extra: own=own+extra[0]; w=[1]*(len(own)-len(extra[0]))+extra[1]
    return Pred(own,others(star,asof,pop),w)
def rows():
    r=[x for x in csv.DictReader(open(H+'data/forecasts.csv'))]
    for x in r:
        for k in ('issue','last','centre','err','lo','hi','actual'): x[k]=float(x[k]) if x[k] not in('',None) else None
    return r
def wq(v,w,q):
    v=np.asarray(v);w=np.asarray(w);o=np.argsort(v);c=np.cumsum(w[o])/w.sum(); return v[o][np.searchsorted(c,q-1e-12)]
def zof(x):
    if x['actual']: return abs(x['actual']-x['centre'])/x['err'],False
    return max(0,(TODAY-x['centre'])/x['err']),True
def weights(R):
    n={}
    for x in R: n[x['cluster']]=n.get(x['cluster'],0)+1
    return np.array([1/n[x['cluster']] for x in R])
def Kstat(z,w): return wq(z,w,.683)
def boot(R,z,fun,n=10000,seed=1):
    rng=np.random.default_rng(seed); cl=sorted({x['cluster'] for x in R}); idx={c:[i for i,x in enumerate(R) if x['cluster']==c] for c in cl}; out=[]
    for _ in range(n):
        z1=[];w1=[]
        for c in rng.choice(cl,len(cl)):
            for i in idx[c]: z1.append(z[i]); w1.append(1/len(idx[c]))
        out.append(fun(np.array(z1),np.array(w1)))
    return np.percentile(out,[2.5,16,50,84,97.5])
def lcut(c,e,t0): # normal cut at the issue date: log pdf, log sf
    a=stats.norm.logsf((t0-c)/e); return (lambda t: stats.norm.logpdf((t-c)/e)-np.log(e)-a),(lambda t: stats.norm.logsf((t-c)/e)-a)
def bits(x,pop=None):
    P=pred(x['star'],x['issue'],pop); last=x['last']; S0b=P.sf(x['issue']-last)[0]
    t=x['actual'] or TODAY; b=(P.pdf(t-last)[0] if x['actual'] else P.sf(t-last)[0])/S0b
    if x['sort']=='E':
        lp,ls=lcut(x['centre'],x['err'],x['issue']); lf=(lp if x['actual'] else ls)(t); lit=(lf-np.log(b))/np.log(2); f=np.exp(lf)
    else:
        a=max(x['lo'],x['issue']); L=x['hi']-a; f=(1/L if a<=t<=x['hi'] else 0) if x['actual'] else max(0,min(1,(x['hi']-t)/L)); lit=np.log2(f/b) if f>0 else -np.inf
    return lit,np.log2((.95*f+.05*b)/b),b
def check(pop=None):
    u=[];lab=[]
    for s in (pop or GAL+FAST):
        c=clean(D,s)
        for i in range(1,len(c)):
            u.append(1-Pred(c[:i],[clean(D,o) for o in (pop or GAL+FAST) if o!=s]).sf(c[i])[0]); lab.append(s)
    u=np.array(u); print('n',len(u),'KS p %.3f'%stats.kstest(u,'uniform').pvalue,'inside middle 68: %.2f'%np.mean((u>.16)&(u<.84)),'95: %.2f'%np.mean((u>.025)&(u<.975)));
    for s in dict.fromkeys(lab): print(' ',s,np.round(u[[l==s for l in lab]],2))
    return u
def scores(pop=None,quiet=False):
    R=[x for x in rows() if x['tier']=='P' and x['sort']=='E']; z=[];lim=[]
    for x in R: a,b=zof(x); z.append(a);lim.append(b)
    z=np.array(z);w=weights(R)
    if not quiet:
        print('sort E: forecasts',len(R),'clusters',len(set(x['cluster'] for x in R)))
        for x,a,b in sorted(zip(R,z,lim),key=lambda q:(q[0]['star'],q[0]['issue'])): print(f"  {x['star']:13s}{x['who'][:27]:28s}{x['centre']:8.2f} +-{x['err']:5.2f} {'silent' if not x['actual'] else '%.2f'%x['actual']:>8s} |z| {'>' if b and a>0 else ('open' if b else '')}{a:.2f}")
    K=Kstat(z,w); q=boot(R,z,Kstat); F1=(w*(z<=1)).sum()/w.sum(); F2=(w*(z<=2)).sum()/w.sum()
    print('K %.2f  95%% %.2f to %.2f (68%% %.2f to %.2f)'%(K,q[0],q[4],q[1],q[3]),'| inside 1 sigma %.2f, 2 sigma %.2f'%(F1,F2),'| median |z| %.2f'%wq(z,w,.5))
    R2=[x for x in rows() if x['tier']=='P' and x['sort'] in 'EW']; bl=[bits(x,pop) for x in R2]; w2=weights(R2)
    if not quiet:
        for x,b in zip(R2,bl): print(f"  {x['star']:13s}{x['who'][:27]:28s} literal {b[0]:10.1f} forgiving {b[1]:6.2f} bits")
    cl={}
    for x,b in zip(R2,bl): cl.setdefault(x['cluster'],[]).append(b[1])
    m=np.array([np.mean(v) for v in cl.values()]); rng=np.random.default_rng(2); bs=[rng.choice(m,len(m)).sum() for _ in range(10000)]
    print('forgiving bits: sum over %d clusters %.2f (95%% %.1f to %.1f), mean %.2f; forecasts better than baseline %d of %d'%(len(m),m.sum(),*np.percentile(bs,[2.5,97.5]),m.mean(),sum(b[1]>0 for b in bl),len(bl)))
    print('  per cluster',{k:round(float(np.mean(v)),2) for k,v in cl.items()}); return K,q,m
def models(pop=None):
    t0=D['T CrB']['last']; O=others('T CrB',9999,pop); iv=[79.74]; i=D['T CrB']['old']
    A=Pred(iv,O); B=Pred(iv+[i['1787_1866']],O); C=Pred(iv+[i['1787_1866'],i['1217_1787']/7],O,[1,1,7]); return t0,{'A':A,'B':B,'C':C}
def table(pop=None,quiet=False):
    t0,M=models(pop); pw={'A':.5,'B':.25,'C':.25}; s={k:m.sf(TODAY-t0)[0] for k,m in M.items()}; tot=sum(pw[k]*s[k] for k in M); post={k:pw[k]*s[k]/tot for k in M}
    print('silence so far:',{k:round(v,3) for k,v in s.items()},'weights now',{k:round(v,3) for k,v in post.items()},'typical scatter in ln', {k:round(m.scatter()[0],3) for k,m in M.items()})
    P=lambda k,t:1-M[k].sf(t-t0)[0]/s[k]; mix=lambda t:sum(post[k]*P(k,t) for k in M); out=[]
    e=[TODAY]+[2027+.5*i for i in range(0,11)]
    for a,b in zip(e[:-1],e[1:]):
        r=[P(k,b)-P(k,a) for k in 'ABC']+[mix(b)-mix(a),mix(b)]; out.append((a,b,*r))
        if not quiet: print('  %.2f-%.2f  A %.3f B %.3f C %.3f | mix %.3f  sum %.3f  if silent until then %.3f'%(a,b,*r,r[3]/(1-mix(a))))
    g=np.arange(TODAY,2300,.05); 
    med={k:g[np.argmax(1-M[k].sf(g[::20]-t0)/s[k]>=.5)*20] for k in M}; mg=sum(post[k]*(1-M[k].sf(g[::20]-t0)/s[k]) for k in M); print('median date',{k:round(float(v),1) for k,v in med.items()},'mix %.1f'%g[::20][np.argmax(mg>=.5)],'| next 12 months A %.3f B %.3f C %.3f mix %.3f'%(*[P(k,TODAY+1) for k in 'ABC'],mix(TODAY+1)),'| 5 years mix %.3f'%mix(TODAY+5)); return out,post
def orbit():
    P0=227.5687; j=(2402735,2431860); f=lambda P:abs(((j[1]-j[0])/P+.5)%1-.5); d=f(P0); p=2*d
    print('1866 to 1946: %.3f orbits, distance %.4f, chance %.4f, after 8 trials %.3f'%((j[1]-j[0])/P0,d,p,1-(1-p)**8))
    for x in json.load(open(H+'data/orbit.json'))['periods']: q=2*f(x['P']); print('  P=%.4f (%s): orbits %.3f distance %.3f chance %.3f, 8 trials %.3f'%(x['P'],x['src'],(j[1]-j[0])/x['P'],q/2,q,1-(1-q)**8))
    ph=json.load(open(H+'data/orbit.json'))['four']; ph=np.sort(np.array(ph)%1); arc=1-np.max(np.diff(np.append(ph,ph[0]+1))); print('four phases',ph,'shortest arc %.3f chance %.4f'%(arc,4*arc**3))
    o=json.load(open(H+'data/orbit.json'))['rsoph']; e=[2414442,2417577,2427297,2431786,2436399,2439791,2446094,2453779,o['jd2021']]
    for lab,sel in (('all nine',e),('without 1907 and 1945',[x for x in e if x not in(2417577,2431786)])):
        for P in (o['P']-o['e'],o['P'],o['P']+o['e']):
            a=2*np.pi*(np.array(sel)/P%1); n=len(a); r=abs(np.exp(1j*a).mean()); z=n*r*r; print('  RS Oph',lab,'P=%.1f R=%.2f Rayleigh p=%.2f'%(P,r,np.exp(-z)*(1+(2*z-z*z)/(4*n))))
def controls():
    R=[x for x in rows() if x['tier']=='P' and x['sort']=='E']; w=weights(R); rng=np.random.default_rng(5); lim=np.array([not x['actual'] for x in R]); cl=[x['cluster'] for x in R]; ks={1:[],3:[]}
    for f in (1,3):
        for _ in range(4000):
            c={k:rng.normal() for k in set(cl)} # forecasts of one cluster share half of the error variance
            z=f*np.abs(np.array([.7071*c[k] for k in cl])+.7071*rng.normal(size=len(R))); ks[f].append(Kstat(z,w))
        print('invented forecasters, errors %d times too small: K median %.2f, 95%% %.2f to %.2f'%(f,*np.percentile(ks[f],[50,2.5,97.5])))
    m,s=79.86,1.53; F=lambda t:stats.norm.cdf((t-m)/s); t=80.415; e=80.415+(2027-2026.526); print('Pei check: rest of 2026 %.3f (printed 0.302), 12 months %.3f (printed 0.569)'%((F(e)-F(t))/(1-F(t)),(F(t+1)-F(t))/(1-F(t))))
if __name__=='__main__':
    a=sys.argv[1]; V={'main':None,'V1 Galactic only':GAL}
    if a=='check': [ (print('##',k),check(p)) for k,p in V.items()]
    if a=='scores': [ (print('##',k),scores(p,k!='main')) for k,p in V.items()]
    if a=='table': [ (print('##',k),table(p)) for k,p in V.items()]
    if a=='orbit': orbit()
    if a=='controls': controls()
