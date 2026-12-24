import io,contextlib,glob
with contextlib.redirect_stdout(io.StringIO()):
    from r5c import *; from r9_family import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
with contextlib.redirect_stdout(io.StringIO()): A,AT,DD,pic,cv,c=go('x',sorted(glob.glob(C+'/chain_log19_*.npz')))
fig,ax=plt.subplots(1,2,figsize=(13.5,7.2),width_ratios=[1,1.25]); a=ax[0]; col=dict(A='tab:red',B='tab:purple',C='tab:brown')
i3=3; fx,fy=DD['m1'][cv,i3],DD['m2'][cv,i3]; h,xe,ye=np.histogram2d(fx,fy,[np.arange(-1.2,1.61,.05),np.arange(-.8,.81,.04)]); from scipy.ndimage import gaussian_filter; h=gaussian_filter(h,1.); o=np.sort(h.ravel())[::-1]; cu=np.cumsum(o)/o.sum(); lv=[o[np.searchsorted(cu,.95)],o[np.searchsorted(cu,.68)]]
a.contourf(.5*(xe[1:]+xe[:-1]),.5*(ye[1:]+ye[:-1]),h.T,levels=[*lv,h.max()*1.01],colors=['#fde0c5','#f3a36b'],zorder=0)
S=np.where(f&(x>-36)&(x<-26.5)&(D['d']>.62)&(D['d']<1.85))[0]; a.errorbar(D['a'][S],D['b'][S],np.sqrt(D['v2'][S]),np.sqrt(D['v1'][S]),fmt='.',c='k',ms=5,lw=.5,alpha=.65,label='every star in the spur box with the colour of GD-1\n(Gaia DR4, no cut on motion)')
for m in 'ABC': a.plot(np.interp(-31.5,*[CUR[m][0],CUR[m][1]]),np.interp(-31.5,CUR[m][0],CUR[m][2]),'*',ms=17,c=col[m],mec='w',label=f'model {m} of Bonaca+ 2019 (an example of the family)')
a.plot([],[],'s',c='#f3a36b',label='single flybys that make the picture and\n|dVr| < 1 km/s: 68 and 95 % (re-run by us)'); a.axhline(0,c='.6',lw=.6); a.axvline(0,c='.6',lw=.6); a.set(xlim=(-1.2,1.6),ylim=(-.8,1.05),xlabel='motion along the stream, spur minus stream [mas/yr]',ylabel='motion across the stream [mas/yr]',title='The spur stars sit at zero'); a.legend(fontsize=7.5,loc='upper center',bbox_to_anchor=(.5,-.12),ncol=1)
a=ax[1]; g=np.arange(-35,-28.9,.25); n=len(AT); B=np.array([[np.interp(p,AT,r) for p in g] for r in DD['m1'][cv]]); B[g[None,:]>DD['top'][cv][:,None]]=np.nan; Q=np.nanpercentile(B,[2.5,16,84,97.5],0); a.fill_between(g,Q[0],Q[3],color='#fde0c5'); a.fill_between(g,Q[1],Q[2],color='#f3a36b',label='re-run family: 68 and 95 %')
for m in 'ABC': a.plot(CUR[m][0],CUR[m][1],c=col[m],lw=2.2,label=f'model {m}, printed 2019 (drawn only where it exists)')
co=np.loadtxt(C+'/spur_clean.txt',usecols=range(1,8)); a.errorbar(co[:,0],co[:,4],np.loadtxt(C+'/spur_clean.txt',usecols=(6,)),fmt='o',ms=3.5,c='.55',lw=.6,label=f'{len(co)} spur stars, Gaia DR4')
for (p,m,e,_,_),w in zip(ME,(1.5,1.5,1.75)): a.errorbar(p if p>-34 else -34.5,m,np.hypot(e,SY),xerr=w,fmt='s',c='k',ms=8,lw=2.2,zorder=5)
a.axhline(0,c='tab:blue',lw=1,ls='--'); a.set(xlim=(-36.5,-26.3),ylim=(-.7,1.3),xlabel='position along the stream phi1 [deg]',ylabel='spur minus stream, along [mas/yr]   (0.1 = 3.7 km/s)',title='No kick is seen: -0.028 +- 0.014 (+- 0.015) mas/yr'); a.legend(fontsize=7.5,loc='upper center',bbox_to_anchor=(.5,-.12),ncol=2)
t=a.secondary_yaxis('right',functions=(lambda y:y/.00178,lambda p:p*.00178)); t.set_ylabel('the same as a distance: spur behind the stream [pc]')
plt.tight_layout(); plt.savefig(C+'/fig_check2.png',dpi=120); print('plot ok, spur box stars',len(S),'family states',cv.sum())
