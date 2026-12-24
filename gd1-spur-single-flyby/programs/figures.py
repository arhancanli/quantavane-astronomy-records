"""Both figures, from tables/ only.   python programs/figures.py   (numpy, matplotlib)"""
import os,csv,json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); T=lambda n:list(csv.DictReader(open('tables/'+n))); F=lambda r,k:np.array([float(x[k]) if x[k] not in('','nan') else np.nan for x in r])
plt.rcParams.update({'font.size':9.5,'axes.titlesize':10,'font.family':'serif','mathtext.fontset':'stix','pdf.fonttype':42}); OR=['#fddcbd','#f3a064']; CO=dict(A='#c62828',B='#7e57c2',C='#795548')
def wq(x,w,q): k=np.isfinite(x); i=np.argsort(x[k]); c=np.cumsum(w[k][i]); return np.interp(np.array(q)*c[-1],c,x[k][i])
S=T('spur_box_all_stars.csv'); C=T('printed_curves_2019_fig4.csv'); Y=T('flybys.csv'); U={(r['galaxy'],r['seed']):float(r['effective']) for r in T('flyby_runs.csv')}; M={r['what']:r for r in T('motion.csv')}
gal=np.array([r['galaxy'] for r in Y]); W=F(Y,'weight')*np.array([U[r['galaxy'],r['seed']] for r in Y]); vr=np.abs(F(Y,'dVr_m33.7'))<1; PC='along_m34.5 along_m33.7 along_m31.5 along_m30.0 along_m28.5'.split(); px=[-34.5,-33.7,-31.5,-30,-28.5]
# ---- figure 1
fig,ax=plt.subplots(1,2,figsize=(10.4,4.5),width_ratios=[1,1.28]); a=ax[0]; age=F(Y,'time_Gyr'); k=(gal=='log19')&vr&(age>=.25); g=np.random.default_rng(3); X,Z,w=F(Y,'along_m31.5')[k],F(Y,'across_m31.5')[k],W[k]; ok=np.isfinite(X+Z); X,Z,w=X[ok],Z[ok],w[ok]
gx,gy=np.linspace(-1.2,1.7,117),np.linspace(-.8,1.,73); D=np.zeros((73,117)); 
for x,z,q in zip(X,Z,w): D+=q*np.exp(-.5*(((gx[None]-x)/.07)**2+((gy[:,None]-z)/.045)**2))
f=np.sort(D.ravel())[::-1]; c=np.cumsum(f)/f.sum(); l68,l95=f[np.searchsorted(c,.68)],f[np.searchsorted(c,.95)]; a.contourf(gx,gy,D,[l95,l68,D.max()*1.01],colors=OR)
a.axhline(0,c='.6',lw=.7); a.axvline(0,c='.6',lw=.7); a.errorbar(F(S,'along'),F(S,'across'),F(S,'across_err'),F(S,'along_err'),fmt='o',ms=2.4,c='k',lw=.45,zorder=3)
for n in 'ABC':
    r=[q for q in C if q['model']==n]; m=lambda c:np.interp(-31.5,F(r,'phi1'),F(r,c)); a.plot(m('along'),m('across'),'*',ms=13,mfc=CO[n],mec='w',zorder=5)
a.set(xlim=(-1.2,1.7),ylim=(-.8,1.),xlabel=r'motion along the stream, spur minus stream [mas yr$^{-1}$]',ylabel=r'motion across the stream [mas yr$^{-1}$]',title='All stars of the right colour in the spur box'); a.text(.06,-.74,'no cut on motion',fontsize=8.5,color='.3')
from matplotlib.patches import Patch; from matplotlib.lines import Line2D
a.legend(handles=[Line2D([],[],marker='o',ls='',ms=3,c='k',label='stars, Gaia DR4'),Patch(color=OR[1],label='flybys, 68%'),Patch(color=OR[0],label='flybys, 95%')]+[Line2D([],[],marker='*',ls='',ms=9,mfc=CO[n],mec='w',label='printed model '+n+(' (main)' if n=='A' else '')) for n in 'ABC'],fontsize=7.6,loc='upper left',framealpha=.9)
a=ax[1]; qs=np.array([wq(F(Y,c)[k],W[k],[.025,.16,.84,.975]) for c in PC]).T; a.fill_between(px,qs[0],qs[3],color=OR[0]); a.fill_between(px,qs[1],qs[2],color=OR[1])
for n in 'ABC': r=[q for q in C if q['model']==n]; a.plot(F(r,'phi1'),F(r,'along'),c=CO[n],lw=2,label='printed model '+n)
s=F(S,'probability')>.5; a.errorbar(F(S,'phi1')[s],F(S,'along')[s],F(S,'along_err')[s],fmt='o',ms=3,c='.45',lw=.6,label='%d likely spur stars'%s.sum()); a.axhline(0,c='.4',lw=.8,ls='--')
for i,(n,x) in enumerate((('piece 1',(-36,-33)),('piece 2',(-33,-30)),('piece 3',(-30,-26.5)))): r=M[n]; a.errorbar(sum(x)/2,float(r['along']),np.hypot(float(r['along_err']),.015),xerr=(x[1]-x[0])/2,fmt='s',c='k',ms=6,lw=1.8,zorder=6,label='common motion, three pieces' if i==0 else None)
a.set(xlim=(-36.5,-26.3),ylim=(-.55,1.25),xlabel=r'position along the stream, $\phi_1$ [deg]',ylabel=r'motion along, spur minus stream [mas yr$^{-1}$]',title='The spur does not lag behind'); a.legend(fontsize=7.8,loc='upper left',ncol=2)
J=json.load(open('tables/flyby_summary.json'))['log19']; b=a.secondary_yaxis('right',functions=(lambda y:(y-J['zero'])/J['slope']*100,lambda d:d*J['slope']/100+J['zero'])); b.set_ylabel('the same as a distance: spur behind the stream [pc]'); plt.tight_layout(); plt.savefig('figures/motion.pdf'); plt.savefig('figures/motion.png',dpi=130); plt.close()
# ---- figure 2
fig,ax=plt.subplots(1,2,figsize=(10.4,3.5),width_ratios=[1.45,1]); a=ax[0]; R=T('stars_moving_with_stream.csv'); a.plot(F(R,'phi1'),F(R,'height_deg'),'.',ms=3.2,c='.55'); a.plot(F(S,'phi1')[s],F(S,'height_deg')[s],'o',ms=3.4,c=CO['A'],label='likely spur stars (found without a cut on motion)'); a.add_patch(plt.Rectangle((-36,.62),9.5,1.23,fc='none',ec='k',lw=1)); a.text(-41,-.95,'gap',ha='center'); a.annotate('',(-41,-.35),(-41,-.75),arrowprops=dict(arrowstyle='->',lw=.8)); a.set(xlim=(-58,-15),ylim=(-1.9,2.6),xlabel=r'position along the stream, $\phi_1$ [deg]',ylabel='height above the stream [deg]',title='GD-1 in Gaia DR4: stars that move with the stream'); a.legend(fontsize=8,loc='upper left')
a=ax[1]; bins=np.arange(-400,1401,50)
x=np.clip(F(Y,'dist_m31.5'),-399,1399)
for g,c,n in(('log19',OR[1],'Galaxy of 2019'),('modern','#4b6ea9','modern Galaxy')):
    for old in(True,False): k=(gal==g)&np.isfinite(x)&((age>=.25)==old); a.hist(x[k],bins,weights=W[k]/W[k].sum(),histtype='stepfilled' if g=='log19' and old else 'step',color=c if old else ('#c9762f' if g=='log19' else c),lw=1.7 if old else 1.,ls='-' if old else ':',label=(n if old else n+', recent'))
a.axvspan(J['d']-J['e'],J['d']+J['e'],color='k',alpha=.75,lw=0,label='measured, from the motion'); a.set(xlabel=r'spur behind the stream at $\phi_1=-31.5$ [pc]',ylabel='share of the group',title='Where the spur should be, and where it is',xlim=(-400,1400)); a.legend(fontsize=8); plt.tight_layout(); plt.savefig('figures/sky_distance.pdf'); plt.savefig('figures/sky_distance.png',dpi=130); print('figures ok')
