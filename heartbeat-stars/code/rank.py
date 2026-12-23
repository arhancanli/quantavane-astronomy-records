"""Rank DR4 orbits by expected tidal signal; flag stars already in a published heartbeat list. -> data/ranked.csv"""
import numpy as np, csv
from astropy.table import Table
t=Table.read('data/dr4_targets.csv',format='csv'); n=len(t)
def c(k):
    x=t[k]; x=x.filled(np.nan) if hasattr(x,'filled') and x.dtype.kind=='f' else np.array(x,float) if x.dtype.kind in 'if' else np.array([float(v) if str(v) not in('','--','null','NaN') else np.nan for v in x]); return np.array(x,float)
G,plx,col,P,e,K,te,lg=[c(k) for k in('g','parallax','bp_rp','period','e','k1','teff','logg')]; Rf,Mf,Rg=c('radius_flame'),c('mass_flame'),c('radius_gspphot')
tc=np.interp(col,[-.3,0,.3,.6,.82,1.1,1.5,2.0,3.0],[20000,9700,7500,6250,5770,4900,4100,3650,3100]); T=np.where(np.isfinite(c('teff_gspphot')),c('teff_gspphot'),np.where(np.isfinite(te),te,tc))
MG=G+5*np.log10(np.clip(plx,.05,None)/100); BC=np.interp(T,[3300,4000,5000,5772,7000,9000,12000,20000],[-1.6,-.9,-.25,0,.05,-.1,-.7,-1.8]); L=10**(-.4*(MG+BC-4.74)); Rsb=np.sqrt(L)*(5772/T)**2
R=np.where(np.isfinite(Rf),Rf,np.where(np.isfinite(Rg),Rg,Rsb)); R=np.where(R>3*Rsb,Rsb,R); Mms=np.interp(T,[3300,4000,5000,5772,6500,7500,9500,12000,20000],[.3,.6,.82,1,1.3,1.7,2.4,3.3,7]); M1=np.where(np.isfinite(Mf),Mf,np.maximum(Mms,np.clip(L,.05,None)**.25*.9))
fm=1.0361e-7*(1-e**2)**1.5*K**3*P; s3=np.sin(np.radians(60))**3; m2=np.full(n,.3)*M1
for _ in range(60): m2=(fm/s3*(M1+m2)**2)**(1/3)
a=4.2083*((M1+m2)*P**2)**(1/3); f=R/(a*(1-e)); S=m2/M1*f**3*1e6; dphi=np.hypot(c('tp_e'),2000/P*c('period_error'))/P
good=(K/c('k1_e')>8)&(e/c('e_e')>5)&(f<.55)&(plx/1>.2)&(c('gof')<12)
import astropy.units as u; from astropy.coordinates import SkyCoord
kn=[r for r in csv.DictReader(open('data/known_hb.csv')) if r['list']!='kirk']+[dict(list='kirk',name='KIC '+r[0],ra=r[1],dec=r[2],P=r[3]) for r in ([x.split('\t')[k].strip() for k in (0,3,4,2)] for x in open('data/lit/kirk.tsv') if x[:1].isdigit() and len(x.split('\t'))>4 and x.split('\t')[1].strip()=='1')]
print('known list size',len(kn),'kirk HB',sum(r['list']=='kirk' for r in kn))
a1=SkyCoord(c('ra')*u.deg,c('dec')*u.deg); a2=SkyCoord([float(r['ra']) for r in kn]*u.deg,[float(r['dec']) for r in kn]*u.deg); i,d,_=a1.match_to_catalog_sky(a2); hit=d.arcsec<5
print('targets',n,'good',good.sum(),'known HB among targets',hit.sum(),'of which good',(hit&good).sum()); o=np.argsort(-np.where(good,S,-1))
w=csv.writer(open('data/ranked.csv','w')); w.writerow('source_id,ra,dec,G,bp_rp,plx,ruwe,type,P,P_e,e,e_e,tp,tp_e,w,w_e,K,K_e,sig,gof,teff,R1,M1,m2_60,fill_peri,S_ppm,dphi,known,known_P'.split(','))
ty=t['solution_type']; ids=[str(x) for x in t['source_id']]
for j in o:
    if not good[j]: break
    w.writerow([ids[j],t['ra'][j],t['dec'][j],round(G[j],3),round(col[j],3),round(plx[j],3),t['ruwe'][j],ty[j],P[j],t['period_error'][j],round(e[j],4),t['e_e'][j],t['tp'][j],t['tp_e'][j],t['w'][j],t['w_e'][j],round(K[j],3),t['k1_e'][j],t['significance'][j],t['gof'][j],round(T[j]),round(R[j],2),round(M1[j],2),round(m2[j],3),round(f[j],3),round(S[j],1),round(dphi[j],4),(kn[i[j]]['list']+':'+kn[i[j]]['name']) if hit[j] else '',kn[i[j]]['P'] if hit[j] else ''])
g=good&~hit
for th in (30,100,300,1000,3000): print('S>',th,'new',(g&(S>th)).sum(),'with phase window <0.1',(g&(S>th)&(dphi<.1/3)).sum(),'known',(good&hit&(S>th)).sum())
