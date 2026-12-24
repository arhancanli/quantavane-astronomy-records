"""Three interval laws (spread of ln interval normal; Brownian passage; Weibull), learnt from other novae. The first is the baseline of the first run, the other two come from the independent check."""
import os,sys,importlib.util
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def load(name,path):
    a=sys.argv; sys.argv=['x','none']; s=importlib.util.spec_from_file_location(name,os.path.join(P,path)); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); sys.argv=a; return m
sys.path.insert(0,os.path.join(P,'first_run/code')); base=load('tcrb_base','first_run/code/tcrb_base.py'); chk=load('check_main','check/code/check_main.py'); D=base.load()
LAWS=('ln interval normal','Brownian passage','Weibull'); GAL=['T Pyx','RS Oph','U Sco','V3890 Sgr']; ALL=GAL+['M31N2008-12a','M31N2017-01e','LMC1968-12a']
SHORT={'T Pyx':'TPyx','RS Oph':'RSOph','U Sco':'USco','V3890 Sgr':'V3890','M31N2008-12a':'M12a','M31N2017-01e':'M17e','LMC1968-12a':'LMC'}
def intervals(star,asof=9999,law=0,usco2016=False):
    v=base.clean(D,star,asof) if law==0 else (list(chk.E[SHORT[star]][0]) if asof>2026.9 else chk.known(SHORT[star],asof))
    if star=='U Sco' and usco2016 and asof>2022.43: v=[float(x) for x in v if x<12.3]+[6.70,5.65]
    return v
class Law:
    """next interval of a star from its own intervals and those of others; survival chance S(t), density f(t)"""
    def __init__(s,law,own,others,weights=None):
        s.law=law
        if law==0: s.m=base.Pred(own,others,weights)
        else: s.m=chk.Next(own[:-1] if weights else own,others,'ig' if law==1 else 'wb',extra=(weights[-1],own[-1]*weights[-1]) if weights else None)
    def S(s,t): return float(s.m.sf(t)[0]) if s.law==0 else s.m.sf(t)
    def f(s,t): return float(s.m.pdf(t)[0]) if s.law==0 else s.m.pdf(t)
T0=1946.107; NOW=2026.98; I1,I2,I3=79.74,78.39,570.08
def records(law,others,cycles=7):
    """T CrB: A = 1866 and 1946 only, B = 1787 too, C = 1217 too"""
    return {'A':Law(law,[I1],others),'B':Law(law,[I1,I2],others),'C':Law(law,[I1,I2,I3/cycles],others,[1,1,cycles])}
def chance(M,q=dict(A=.5,B=.25,C=.25)):
    """functions of the date: chance that the star has erupted by then, given silence until NOW, for A, B, C and the mixture"""
    s={k:m.S(NOW-T0) for k,m in M.items()}; tot=sum(q[k]*s[k] for k in M); g={k:(lambda t,k=k:1-M[k].S(t-T0)/s[k]) for k in M}; g['mix']=lambda t:sum(q[k]*s[k]/tot*g[k](t) for k in M); return g,s
