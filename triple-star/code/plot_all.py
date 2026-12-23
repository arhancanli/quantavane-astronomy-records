import numpy as np,sys,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
tic=sys.argv[1]; Z=np.load(f'data/lc_{tic}/all.npz'); S=sorted({k.split('|')[0] for k in Z}); P0=float(sys.argv[2])
fig,ax=plt.subplots(len(S),1,figsize=(17,2.7*len(S)))
for a,s in zip(ax,S):
    for p,c in (('QLP','k'),('TESS-SPOC','C0'),('GSFC-ELEANOR-LITE','C1')):
        if f'{s}|{p}|t' not in Z: continue
        t=Z[f'{s}|{p}|t']; q=Z[f'{s}|{p}|q']; col='SAP_FLUX' if p!='GSFC-ELEANOR-LITE' else 'CORR_FLUX'
        f=Z[f'{s}|{p}|{col}']; g=np.isfinite(t)&np.isfinite(f)
        if p=='QLP': q2=(q&4095)==0; g1=g&q2; b=g&~q2
        else: g1=g&(q==0); b=g&(q!=0)
        m=np.nanmedian(f[g1]); off={'QLP':0,'TESS-SPOC':-.06,'GSFC-ELEANOR-LITE':-.12}[p]
        a.plot(t[b],f[b]/m+off,'.',ms=1.5,c='salmon'); a.plot(t[g1],f[g1]/m+off,'.',ms=2,c=c)
    a.set_ylim(.8,1.05); a.set_ylabel('S'+s); a.set_xticks(np.arange(np.ceil(np.nanmin(t)),np.nanmax(t),1)); a.tick_params(labelsize=7); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig(f'plots/all_{tic}.png',dpi=75)
