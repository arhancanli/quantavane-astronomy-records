"""All numbers of the answer, from the files in results/ (program 1) and the printed forecasts."""
import json,glob,re,os,numpy as np
from scipy.stats import chi2,poisson
def gar(k,c): a=(1-c)/2; return (chi2.ppf(a,2*k)/2 if k else 0., chi2.ppf(1-a,2*k+2)/2)
old={(d['kin'],d['act'],d['H']):d for d in (json.load(open(f)) for f in glob.glob('results/oldcal_*.json'))}
def verdict(E): p=np.exp(-E); return 'FALLS' if np.exp(-E/2)<.05 else ('HOLDS' if p>=.05 and E>=1 else 'CANNOT TELL')
o=old[('G',0,22.1)]; print('== 1I-like (H 22.1), exposure before 1I %.2f, after %.2f au^3'%(o['pre'],o['post']))
lo,hi=gar(1,.683); print('K1 density from 1I alone, 2010.5-Oct 2017: %.2f (%.2f to %.2f) per au^3; Do et al. 0.2'%(1/o['pre'],lo/o['pre'],hi/o['pre']))
X=o['pre']+o['post']; print('density today, one inert object: %.3f, 68%% %.3f-%.3f, 95%% %.4f-%.3f; exposure twice / half: %.3f / %.3f'%(1/X,*[z/X for z in gar(1,.683)],*[z/X for z in gar(1,.95)],.5/X,2/X))
for kin in ('young','M'): q=old[(kin,0,22.1)]; print('   speeds of %s stars: %.3f; expected after 1I for 0.2: %.2f'%(kin,1/(q['pre']+q['post']),.2*q['post']))
for nm,n in (('0.1',.1),('Do 0.2',.2),('0.24',.24)): E=n*o['post']; print('D2 density %s: expected after 1I %.2f, chance of none %.2f, half exposure %.2f -> %s'%(nm,E,np.exp(-E),np.exp(-E/2),verdict(E)))
yr=9.18; E1=.2*1.4142*yr; print('D1 Do et al. with their own volume, Pan-STARRS 1 alone for %.2f years: %.2f, chance of none %.3f -> %s'%(yr,E1,np.exp(-E1),verdict(E1)))
yrs=old[('G',0,22.1)]['rates']['2022.0-2026.98']; print('one more year of nothing: exposure +%.2f; density %.3f; density 0.2 then expected %.2f, chance of none %.2f; years from now until 0.2 falls (P<0.05): %.1f'%(yrs,1/(X+yrs),.2*(o['post']+yrs),np.exp(-.2*(o['post']+yrs)),max(0,(3.0-.2*o['post'])/(.2*yrs))))
print('one more inert find in the next year: density %.3f'%(2/(X+yrs)))
print('== active objects (2I, 3I)')
for H in (8,9,10,11,12,13):
    d=old[('G',1,H)]; T=d['pre']+d['post']; print('M %d: exposure %.3g au^3; density for 2 finds %.2g (68%% %.2g-%.2g, 95%% %.2g-%.2g), for 1 find %.2g; finds a year now at that density %.2f'%(H,T,2/T,*[z/T for z in gar(2,.683)],*[z/T for z in gar(2,.95)],1/T,2/T*d['rates']['2022.0-2026.98']))
print('   ATLAS north alone, M 9: %.0f au^3 a year (Seligman et al. 2025, Figure 8 at H 12.5: 600)'%old[('G',1,9)]['rates']['ATN'])
# size laws over the old surveys
Hg=sorted(H for k,a,H in old if k=='G' and a==0); post=np.array([old[('G',0,H)]['post'] for H in Hg]); pre=np.array([old[('G',0,H)]['pre'] for H in Hg])
Hz=np.arange(5,25,.02)+.01
def fold(H,Y,q,n=.1,Hmin=5.,H0=22.25):
    H,Y=np.array(H,float),np.array(Y,float); k=Y>0; a=(q-1)/5; L=np.interp(Hz,H[k],np.log10(Y[k])); s=(np.log10(Y[k][-1])-np.log10(Y[k][-2]))/(H[k][-1]-H[k][-2]); L=np.where(Hz>H[k][-1],np.log10(Y[k][-1])+s*(Hz-H[k][-1]),L); return float(np.sum((n*a*np.log(10)*10**(a*(Hz-H0))*10**L)[Hz>=Hmin])*.02)
print('== S1 size laws, old surveys since 19 Oct 2017, n(Hr<=22)=0.1, all inert')
for q in (2.5,2.8,3.,3.5,4.): print('q %.1f:'%q,'; '.join('from H %d: %.2f, chance of 0 %.2g, of <=2 %.2g, half exposure %.2g/%.2g'%(h,E,np.exp(-E),poisson.cdf(2,E),np.exp(-E/2),poisson.cdf(2,E/2)) for h in (5,12,17) for E in [fold(Hg,post,q,Hmin=h)]))
def grid(which,kind,k=3):
    H=[];Y=[]
    for f in glob.glob('results/%s_%s_det_H*.npz'%(which,kind)):
        z=np.load(f); H.append(float(re.search(r'_H([\d.]+)\.npz',f).group(1))); Y.append(float(z['w'][()] if z['w'].ndim==0 else z['w'])*len(z['t%d'%k]))
    i=np.argsort(H); return np.array(H)[i],np.array(Y)[i]*(10/3 if which=='base' else 1)
print('== Rubin'); D={2.5:514,2.8:244,3.:168,3.5:87.1,4.:58.6}
for which in ('all','lsst'):
    if not glob.glob('results/%s_inert_det_H25*'%which): print(which,'not ready'); continue
    for k in (3,4):
        H,Y=grid(which,'inert',k); print(which,'%d nights: expected finds for n(Hr<=22)=0.1:'%k,{q:round(fold(H,Y,q),3) for q in D},' only 1I-like H 22.4, density 0.1: %.4f'%(.1*10**np.interp(22.4,H[Y>0],np.log10(Y[Y>0]))))
    Ha,Ya=grid(which,'act'); print(which,'active, three nights: expected at the density of 2 finds:',{int(h):round(float(y*2/(old[('G',1,h)]['pre']+old[('G',1,h)]['post'])),2) for h,y in zip(Ha,Ya) if ('G',1,int(h)) in old})
if glob.glob('results/base_inert_det_H25*'):
    H,Y=grid('base','inert',3); H4,Y4=grid('base','inert',4); print('K3 ten-year baseline, finds for n=0.1: mine',{q:round(fold(H,Y,q),1) for q in D},'printed',{q:round(D[q]*.1,1) for q in D},'four nights',{q:round(fold(H4,Y4,q),1) for q in D})
    I=lambda H,Y,h:10**np.interp(h,H[Y>0],np.log10(Y[Y>0]))
    for which in ('lsst','all'):
        h,y=grid(which,'inert',3); h4,y4=grid(which,'inert',4); F={q:fold(h,y,q)/(fold(H,Y,q)/10) for q in D}; F4={q:fold(h4,y4,q)/(fold(H4,Y4,q)/10) for q in D}; f1=I(h,y,22.)/(I(H,Y,22.)/10); f0=I(h,y,20.)/(I(H,Y,20.)/10)
        print(which,'worth in baseline years, three nights',{q:round(v,3) for q,v in F.items()},'four nights',{q:round(v,3) for q,v in F4.items()},'at H 22 %.3f, H 20 %.3f'%(f1,f0))
        f=max(F[4.],f1)
        for nm,r in [('Dorsey 51 in 10 y (q 2.5)',(5.1,F[2.5])),('Dorsey 6 in 10 y (q 4)',(.59,F[4.])),('Dorsey 123 in 10 y',(12.3,F[2.5])),('Hoover 1 a year',(1,f1)),('Hoover 3 a year',(3,f1)),('Marceta 15 a year',(15,f1)),('Marceta 70 a year',(70,f1)),('Albornoz 0.2 a year',(.2,F[4.])),('Albornoz 100 a year',(100,f1)),('Albornoz 1800 a year',(1800,f1)),('Rice 100 a year',(100,f1))]:
            E=r[0]*r[1]; print('   %-28s expected %.3g, chance of none %.2g -> %s; baseline years needed to exclude (P<0.05): %.2f'%(nm,E,np.exp(-E),verdict(E),3/r[0]))
print('== Rubin forecasts with Dorsey et al.\'s own ten-year numbers as yardstick (no baseline needed)')
for which in ('all','lsst'):
    H,Y=grid(which,'inert',3); f={q:fold(H,Y,q)/(D[q]*.01) for q in D}; print(which,'worth in printed LSST years:',{q:round(v,2) for q,v in f.items()})
    for nm,r in (('Hoover 0.9 a year',.9),('Hoover 1.9 a year',1.9),('Marceta 15',15),('Marceta 70',70),('Albornoz 100',100),('Albornoz 1800',1800)):
        E=r*f[4.]; e2=E*540/3651; print('   %-18s every visit searched: %.3g, chance of none %.2g -> %s; times the asteroid share (at most 540/3651): %.3g, %.2g -> %s'%(nm,E,np.exp(-E),verdict(E),e2,np.exp(-e2),verdict(e2)))
