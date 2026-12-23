"""Checks of key A made after the first answer (labelled so in STATE.md)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,ringfit as F,ringlib as R,rings_keyA as A
wq=F.WG.sum(1); S0=A.loga(R.SATURN); n=14000
def go(e,t,sh=S0,**k): return A.show(A.mcmc(np.log(e.radius.values),A.design(e),k.pop('se',e.sr_.values),sh,wq,n=n,**k),t+' [n=%d]'%len(e))
e=A.sample(); go(e,'main again')
go(e[e.mass>.5],'mass above 0.5'); go(e[e.orbital_period>30],'period above 30 d'); go(e[e.orbital_period>50],'period above 50 d')
k=e.name.str.contains('Kepler|KOI|K2'); go(e[~k],'without Kepler and K2'); go(e[k],'only Kepler and K2'); go(e,'radius errors 1.5 times',se=1.5*e.sr_.values); go(e[e.sr_<.05],'radius error below 5 percent')
q=pd.read_csv('data/ps.csv'); q['k']=q.pl_name.str.lower().str.replace(' ',''); p=e.copy(); m=p.name.str.lower().str.replace(' ','').map(q.drop_duplicates('k').set_index('k').pl_rade)/11.209; print('radii in the archive copy for',m.notna().sum(),'median ratio %.3f'%(m/p.radius).median(),'scatter %.3f'%(1.48*np.nanmedian(abs(m/p.radius-1))),'over 10 percent apart:',[(a,round(b,2),round(c,2)) for a,b,c in zip(p.name,p.radius,m) if abs(c/b-1)>.1]); p.loc[m.notna(),'radius']=m[m.notna()]; go(p,'radii from the archive copy')
# all those cut for errors, age, irradiation put back with their own errors
raw=pd.read_csv('data/catalogue_rows.csv',low_memory=False); raw=raw[raw.detection_type.astype(str).str.contains('Transit')&(raw.orbital_period>15)&raw.mass.between(.3,13)&(raw.radius>.3)&~raw.name.str.contains('AB|Kepler-16 |Kepler-1657')].copy(); a=raw.semi_major_axis.fillna((raw.star_mass.fillna(1)*(raw.orbital_period/365.25)**2)**(1/3)); raw['F']=raw.star_radius**2*(raw.star_teff/5772)**4/a**2; raw['sr_']=((raw.radius_error_min.abs()+raw.radius_error_max.abs())/2/raw.radius).fillna(.1).clip(.02,.5); go(raw,'no quality cuts at all')
# rings that fill the Roche limit: rock and ice-poor rubble
mu=np.exp(A.design(e)@np.median(A.mcmc(np.log(e.radius.values),A.design(e),e.sr_.values,S0,wq,n=8000)[:,2:],0)); rp=1.326*e.mass.values/mu**3*.9354
for rr in (1.0,1.5,2.5,3.5):
    ro=2.456*(rp/rr)**(1/3); sh=np.array([A.loga(R.opaque(max(x,1.3))) if x>1.3 else np.zeros(len(wq)) for x in np.minimum(ro,4.)]); go(e,'opaque ring filling the Roche limit, ring matter %.1f g/cm3 (median outer edge %.2f, below 1.5 for %d)'%(rr,np.median(ro),(ro<1.5).sum()),sh=sh)
# second route: no Markov chain, direct grid over f and width with the relation solved each time
from scipy.optimize import minimize
y=np.log(e.radius.values); X=A.design(e); se=e.sr_.values
def nl(c,f,ls):
    s=np.sqrt(np.exp(2*ls)+se**2); r=y-X@c; a=np.exp(-.5*(r/s)**2)/s; b=(np.exp(-.5*((r[:,None]-S0)/s[:,None])**2)/s[:,None])@wq; return -np.log((1-f)*a+f*b+1e-300).sum()
ff=np.r_[0,.002,.005,.01,.02,.03,.04,.05,.06,.07,.08,.1,.12,.15,.2,.3,.5]; L=[]
for f in ff: 
    c=np.linalg.lstsq(X,y,rcond=None)[0]; best=min((minimize(lambda p: nl(p[1:],f,p[0]),np.r_[l0,c-[d,0,0,0]],method='Nelder-Mead',options=dict(maxiter=6000,xatol=1e-4,fatol=1e-4)).fun for l0 in (-2.4,-3) for d in (0,.05))); L.append(best)
L=np.array(L); p=np.exp(L.min()-L); g=np.linspace(0,.5,2001); pp=np.interp(g,ff,p); cu=np.cumsum(pp)/pp.sum(); print('second route (profile likelihood): best f',ff[np.argmin(L)],' 95%% point of the profile %.3f, rise of 1.35 at f=%.3f'%(g[np.searchsorted(cu,.95)],np.interp(1.35,(L-L.min())[np.argmin(L):],ff[np.argmin(L):])))
