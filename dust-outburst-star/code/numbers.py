import numpy as np,json,csv,math,sys
# Gaia DR4 zero points (catalogue magnitude + 2.5 log10 of the catalogue flux). Version 1 used those of DR3 by mistake: 25.687, 25.339, 24.748.
Z=dict(G=25.6237,BP=25.3313,RP=24.7747)
BC_G=+0.042   # bolometric correction that Gaia DR4 gives for this star (bc_flame): M_bol = M_G + BC_G. Version 1 had -0.06.
def arr(lc,B):
    t,f,e=(np.array(x,float) for x in lc[B]); k=np.isfinite(t)&np.isfinite(f)&(f>0)&np.isfinite(e); return t[k],Z[B]-2.5*np.log10(f[k]),1.0857*e[k]/f[k]
from scipy.optimize import brentq,curve_fit; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
PX=1.375; ZP=json.load(open('data/zp.json')); yy,xx=np.mgrid[:241,:241]; E,N=-(xx-120)*PX,(yy-120)*PX; F0={1:309540.,2:171787.}; O={}; rng=np.random.default_rng(3)
sky=[p for p in rng.uniform(-105,105,(400,2)) if np.hypot(*p)>18 and np.hypot(p[0]+12,p[1]-55)>40][:120]
def amp(d,p): m=np.hypot(E-p[0],N-p[1])<8; g=np.exp(-((E[m]-p[0])**2+(N[m]-p[1])**2)/2/(6.4/2.355)**2); ok=np.isfinite(d[m]); return np.linalg.lstsq(np.c_[g,np.ones(m.sum())][ok],d[m][ok],rcond=None)[0][0]
for b in (1,2):
    z=np.load(f'data/diff{b}.npz'); t=z['t']; v=np.array([amp(d,(0,0)) for d in z['D']]); e=np.array([1.48*np.median(abs(np.array([amp(d,p) for p in sky]))) for d in z['D']]); k=F0[b]*10**(-.4*ZP[str(b)]); O[b]=(t,v*k,np.hypot(e*k,.03*abs(v*k)))
t=O[1][0]; r=lambda T:(4.603/3.353)**3*np.expm1(14387.8/4.603/T)/np.expm1(14387.8/3.353/T)
D=1850*3.0857e16; Ls=3.828e26; def_=0
G=json.load(open('data/lcg/6055847232492977408.json')); tg,mg,eg=arr(G,'G'); quiet=tg<3340; g0=np.median(mg[quiet]); MG=g0-5*math.log10(185.)-.878; Teff=5710.; Lst=10**(-.4*(MG+BC_G-4.74)); print('quiet G %.3f scatter %.4f n %d | M_G %.2f L*=%.2f Lsun R*=%.2f Rsun'%(g0,1.48*np.median(abs(mg[quiet]-g0)),quiet.sum(),MG,Lst,math.sqrt(Lst)*(5772/Teff)**2))
R=[]
for i in range(len(t)):
    f1,e1,f2,e2=O[1][1][i],O[1][2][i],O[2][1][i],O[2][2][i]; row=[t[i],f1,e1,f2,e2]
    if t[i]>2019.3:
        s=[brentq(lambda T:r(T)-q,150,4000) for q in np.clip(rng.normal(f1,e1,300)/rng.normal(f2,e2,300),.02,1.6)]; T,dT=np.median(s),np.std(s); x=14387.8/4.603/T; nuF=f2*1e-29*2.998e8/4.603e-6; Ld=4*math.pi*D*D*nuF/(15/math.pi**4*x**4/math.expm1(x))/Ls; A=Ld*Ls/(4*5.67e-8*T**4); row+=[T,dT,Ld,Ld/Lst,A/1.496e11**2,A*4e-3,(278.6/T)**2*math.sqrt(Lst)]
    R.append(row); print('%.2f W1x %.2f+-%.2f W2x %.2f+-%.2f mJy'%tuple(row[:5]),'' if len(row)<6 else 'T %.0f+-%.0f L %.2f Lsun ratio %.3f area %.3f AU2 mass(1um) %.1e kg r_bb %.2f AU'%tuple(row[5:]))
json.dump(R,open('results/ir_numbers.json','w')); m1,m2=[np.median([x[j] for x in R if 2014<x[0]<2018.95]) for j in (1,3)]
Qt=json.load(open('data/quiet.json')); print('quiet star itself (forced, mJy): W1 %.2f W2 %.2f; photosphere expected from K 13.365: W1 %.2f W2 %.2f'%(Qt['W1'][0],Qt['W2'][0],309540*10**(-.4*13.33),171787*10**(-.4*13.34)))
sel=(tg>3320); print('Gaia visits after day 3320 (day, year, dG):',[(round(float(a)),round(2010+float(a)/365.25,2),round(float(m-g0),3)) for a,m in zip(tg[sel],mg[sel])][::1][:30])
for b in ('BP','RP'):
    tb,mb,eb=arr(G,b); q0=np.median(mb[tb<3340]); x=np.interp(tb[tb>3360],tg,mg)-g0; y=mb[tb>3360]-q0; s=np.sum(x*y)/np.sum(x*x); es=np.std(y-s*x)/math.sqrt(np.sum(x*x)); print(b,'/G slope of the dimming %.3f +- %.3f'%(s,es))
print('interstellar for this star: BP/G 1.251, RP/G 0.743')
fig,a=plt.subplots(3,1,figsize=(9,9),sharex=True,gridspec_kw=dict(height_ratios=[1.3,1,1])); a[0].errorbar(2010+tg/365.25,mg,yerr=eg,fmt='k.',ms=5); a[0].invert_yaxis(); a[0].set_ylabel('Gaia G (mag)'); a[0].text(.02,.1,'visible light',transform=a[0].transAxes)
for b,ax,c in ((1,a[1],'tab:blue'),(2,a[2],'tab:red')): ax.errorbar(O[b][0],O[b][1],yerr=O[b][2],fmt='o',color=c,ms=5); ax.axhline(0,color='gray',lw=.7); ax.set_ylabel(f'W{b} change (mJy)'); ax.text(.02,.85,['3.4','4.6'][b-1]+' micron light at the star, WISE/NEOWISE, minus 2014-18 mean',transform=ax.transAxes)
# SPHEREx points taken out on 23 Dec 2026: the blind second measurement (../collision2) found the level uncertain by about 1 mJy
for ax in a: ax.axvspan(2019.1,2019.54,color='orange',alpha=.25)
a[2].set_xlabel('year (orange: the infrared rise lies between these two WISE visits)'); a[0].set_title('Gaia DR4 6055847232492977408'); plt.tight_layout(); plt.savefig('results/lightcurve.png',dpi=90); plt.savefig('note/lightcurve.pdf')
