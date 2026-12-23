"""Hidden-name sheet for the given ids: folded transit, bare and best ring model, residuals, single transits. -> plots/vet_<id>.png"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,json,ringfit as F,ringprep as Q,ringlib as R,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as pl; from rings_run1 import S,ld
OUT=os.environ.get('S2','data/s2'); os.makedirs('plots',exist_ok=True)
for i in sys.argv[1:]:
    r=[x for x in S.itertuples() if x.id==i][0]; s=json.load(open(os.environ.get('S1','data/s1')+f'/{i}.json')); z=dict(np.load(f'{OUT}/{i}.npz')); L=dict(np.load(f'data/lc/{i}.npz')); T=s['T14']; ttv={int(a):b for a,b in s['ttv'].items()}; O,_,n,W=Q.prep(L,r,ttv=ttv,T14=T); C=F.Curve(Q.fold(O,T),r.pl_orbper,T,W); d=z['d']; a,b=np.unravel_index(np.argmin(d),d.shape); N,sc=F.geo(R.SATURN,F.QS[a],F.DS[b]); x=np.concatenate([g[0] for g in C.g])*24; o=np.argsort(x); mb=C.model(z['p'],R.PL,1.); mr=C.model(z['PG'][a,b],N,sc)
    f,ax=pl.subplots(3,1,figsize=(9,10),gridspec_kw=dict(height_ratios=[2,1.3,2])); e=C.e*float(z['beta']); ax[0].errorbar(x,C.y,e,fmt='.',c='.6',ms=3,lw=.6); ax[0].plot(x[o],mb[o],'b',lw=1); ax[0].plot(x[o],mr[o],'r',lw=1); ax[0].set_title('%s n%d S/N %.0f beta %.2f lnB %.1f null max %.1f  ring q=%.2f pa=%.0f  P0: b %.2f lnrho %.2f (star %.2f+-%.2f) ring: k_pl %.4f b %.2f lnrho %.2f u %.2f %.2f'%(i,n,z['sn'],z['beta'],z['lnB'],z['lnBnull'].max() if len(z['lnBnull']) else np.nan,F.QS[a],np.degrees(F.DS[b]),z['p'][1],z['p'][2],z['lr'],z['slr'],np.exp(z['PG'][a,b][0])/sc,*z['PG'][a,b][1:5]),fontsize=7)
    ax[1].errorbar(x,(C.y-mb)*1e6,e*1e6,fmt='.',c='.6',ms=3,lw=.6); ax[1].plot(x[o],(mr-mb)[o]*1e6,'r'); ax[1].plot(x[o],0*x,'b'); q=np.nanpercentile(np.abs(C.y-mb),99)*1.6e6; ax[1].set_ylim(-q,q); ax[1].set_ylabel('ppm')
    for k,t in enumerate(O[:12]):
        bb=np.floor(t[0]/(T/30)); u=np.unique(bb); ax[2].plot([t[0][bb==v].mean()*24 for v in u],[t[1][bb==v].mean()-k*.35*np.exp(2*z['p'][0]) for v in u],'.-',ms=3,lw=.5)
    pl.tight_layout(); pl.savefig(f'plots/vet_{i}.png',dpi=75); pl.close()
