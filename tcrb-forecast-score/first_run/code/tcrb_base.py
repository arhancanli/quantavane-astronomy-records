"""T CrB forecasts, first program: baseline and scores by numerical integration (RULE.md).
Baseline: ln intervals of one star ~ N(mean_j, s_j^2); 1/s_j^2 ~ gamma(nu0/2, nu0 s0^2/2); flat mean."""
import numpy as np, json, os
from scipy import stats
from scipy.special import gammaln, logsumexp
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'
NU=np.exp(np.linspace(np.log(1),np.log(60),40)); S0=np.exp(np.linspace(np.log(.02),np.log(1.5),60))
N,S=np.meshgrid(NU,S0,indexing='ij'); N=N.ravel(); S=S.ravel()
def stat(y,w=None):
    y=np.asarray(y,float); w=np.ones(len(y)) if w is None else np.asarray(w,float)
    m=(w*y).sum()/w.sum(); return len(y),w.sum(),m,(w*(y-m)**2).sum()
def lnev(n,W,SS):
    a=N/2; b=N*S**2/2; return gammaln(a+(n-1)/2)-gammaln(a)+a*np.log(b)-(a+(n-1)/2)*np.log(b+SS/2)
class Pred:
    """prediction of the next interval T (years): mixture over the grid of Student laws in ln T"""
    def __init__(s,own,others,w=None,pooled=False):
        y=np.log(own); n,W,m,SS=stat(y,w); L=np.zeros(len(N))
        for o in others:
            if len(o)>1: k,_,_,q=stat(np.log(o)); L=L+lnev(k,None,q)
        s.lnown=lnev(n,W,SS) if n>1 else np.zeros(len(N))
        s.L=L+s.lnown; s.p=np.exp(s.L-logsumexp(s.L)); s.nu=N+n-1; s.loc=m
        s.sc=np.sqrt((N*S**2+SS)/s.nu*(1+1/W))
        s.ev=logsumexp(L+s.lnown)-logsumexp(L)
    def sf(s,T): T=np.atleast_1d(T); return np.array([(s.p*stats.t.sf((np.log(t)-s.loc)/s.sc,s.nu)).sum() if t>0 else 1. for t in T])
    def pdf(s,T): T=np.atleast_1d(T); return np.array([(s.p*stats.t.pdf((np.log(t)-s.loc)/s.sc,s.nu)/s.sc).sum()/t for t in T])
    def scatter(s): return (s.p*S).sum(),(s.p*N).sum()
def load():
    d=json.load(open(H+'data/eruptions.json')); return d
def clean(d,star,asof=9999,skip=()):
    """clean intervals of a star known at 'asof': both ends erupted before asof and were found before asof"""
    e=[x for x in d[star]['eruptions'] if x['t']<asof and x.get('found',0)<=asof]; out=[]
    for a,b in zip(e[:-1],e[1:]):
        if b.get('clean_from_previous',True) and b.get('prev')==a['t']: out.append(b['t']-a['t'])
    return out
