import json,numpy as np,sys,zipfile,io,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'code'); from common import *; from pix import cut
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
I=json.load(open('data/inner_421.json')); P,T0,th=I['P'],I['T0'],np.array(I['th'])
def trap(p,d,w,i): return -d*np.clip((w-np.abs(p))/max(i,1e-3),0,1)
def tem(p): d,w,i,a,b,c,e,d2=th; return trap(p,d,w,i)+a*np.cos(4*np.pi*p/P)+b*np.cos(2*np.pi*p/P)+c*np.sin(2*np.pi*p/P)+e*np.sin(4*np.pi*p/P)+trap(np.abs(p)-P/2,d2,w,i)
ph=lambda t:(t-T0+P/2)%P-P/2
Z=np.load('data/lc_421256472/all.npz')
fig,ax=plt.subplots(2,3,figsize=(18,11))
for j,(x,s) in enumerate(((1648.92,12),(1656.9,13),(2355.25,38))):
    a=ax[0,j]; off=0
    for p,c in (('QLP','SAP_FLUX'),('TESS-SPOC','SAP_FLUX'),('TESS-SPOC','PDCSAP_FLUX'),('GSFC-ELEANOR-LITE','CORR_FLUX'),('GSFC-ELEANOR-LITE','RAW_FLUX')):
        k=f'{s:04d}|{p}|'
        if k+'t' not in Z: continue
        t=Z[k+'t']; f=Z[k+c]; q=Z[k+'q']; g=np.isfinite(t)&np.isfinite(f)&(np.abs(t-x)<2.6); f=f/np.nanmedian(f[g]); r=f-tem(ph(t)); bad=(q!=0) if p!='QLP' else (q&4095)!=0
        k2=g&(np.abs(t-x)>.45)&~bad; pc=np.polyfit(t[k2]-x,r[k2],2); y=r-np.polyval(pc,t-x)
        T,F,E,N=binit(t[g&~bad],y[g&~bad],.0417); a.plot(T,F*100-off,'.-',ms=4,lw=.5,label=f'{p} {c}'); 
        if (g&bad).any(): a.plot(t[g&bad],y[g&bad]*100-off,'x',c='.7',ms=3)
        off+=.8
    t,f,q,w=cut(s); g=np.isfinite(t)&np.isfinite(f).all((1,2)); t,f,q=t[g],f[g],q[g]
    bk=np.median(f.reshape(len(f),-1)[:,np.argsort(np.median(f,0).ravel())[:60]],axis=1); fb=f-bk[:,None,None]
    for lab,sl in (('cut 3x3',slice(6,9)),('cut 1px',slice(7,8))):
        y=fb[:,sl,sl].sum((1,2)); g=np.abs(t-x)<2.6; y=y/np.median(y[g])-tem(ph(t)); k2=g&(np.abs(t-x)>.45)&(q==0); y-=np.polyval(np.polyfit(t[k2]-x,y[k2],2),t-x); g&=(q==0); T,F,E,N=binit(t[g],y[g],.0417); a.plot(T,F*100-off,'.-',ms=4,lw=.5,label=lab); off+=.8
    a.legend(fontsize=7,loc='lower left'); a.grid(alpha=.3); a.set_title(f'S{s} {x} inner model removed (%, shifted)'); a.set_ylim(-off-.4,1)
    for e in T0+P*np.arange(-700,700):
        if abs(e-x)<2.6: a.axvspan(e-.105,e+.105,color='y',alpha=.25)
    b=ax[1,j]; g=np.abs(t-x)<2.6; b.plot(t[g],bk[g],'k.',ms=2); b.set_title('background; crosses = flagged frames'); b.plot(t[g&(q!=0)],bk[g&(q!=0)],'rx')
    i=(np.abs(t-x)<.15)&(q==0); o=(np.abs(t-x)>.4)&(np.abs(t-x)<.8)&(q==0)&(np.abs(ph(t))>.13); d=fb[o].mean(0)-fb[i].mean(0); 
    ins=b.inset_axes([.62,.55,.35,.42]); ins.imshow(d,origin='lower'); ins.plot(7+0,7,'r+'); ins.set_title('out-in',fontsize=7); print(s,x,'frames in',i.sum(),'out',o.sum(),'3x3 loss frac %.4f'%(d[6:9,6:9].sum()/fb[o].mean(0)[6:9,6:9].sum()),'argmax',np.unravel_index(np.argmax(d),d.shape))
plt.tight_layout(); plt.savefig('plots/second_conj_421.png',dpi=62)
