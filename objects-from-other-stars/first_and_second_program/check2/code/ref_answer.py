"""Referee: reach for interstellar objects under several fits, size laws, folded chances."""
import sys; import importlib.util as iu, numpy as np, json, glob; from scipy.stats import poisson
B=sys.argv[1]; sp=iu.spec_from_file_location('ref_fit',B+'/code/ref_fit.py'); F=iu.module_from_spec(sp); sp.loader.exec_module(F); N=F.N; b=F.bins
def mono(h):
    a=h[0].reshape(N.nv,N.no).copy()
    for v in range(N.nv-2,-1,-1): a[v]=np.maximum(a[v],a[v+1])
    return a.ravel(),h[1],h[2]
h0=F.fit(b[4:],F.weights(None),40); W=F.weights(h0); hA=F.fit(b[2:5],W,40); W=F.weights(hA); hA=F.fit(b[2:5],W,40); hC=F.fit(b[1:8],W,40); fits=dict(A_H20to23=hA,B_H22to28=h0,C_H19to26=hC)
act={x:((F.H>=x[0])&(F.H<x[1])).sum()/F.YR for x in b}
for k,h in fits.items(): print(k,'asteroids predicted/real by size:',' '.join('%d-%d %.2f'%(x[0],x[1],F.predict(x,h,W[x])/act[x]) for x in b))
ys={int(r[0]):r[1:] for r in F.ys}; ref=(ys[2025][1]+ys[2025][2]+ys[2026][1]+ys[2026][2])/F.YR; yf={y:(v[1]+v[2])/ref for y,v in ys.items()}
POST=.2*yf[2017]+sum(yf[y] for y in range(2018,2027)); PRE=.5*yf[2010]+sum(yf[y] for y in range(2011,2017))+.8*yf[2017]; print('reference years by yearly asteroid finds (H 21-25): since 19 Oct 2017 %.2f, 2010.5 to then %.2f'%(POST,PRE))
Hs=[12,14,16,17,18,19,20,21,22.1,23,24,25]; lane={}
for f in glob.glob(B+'/../results/oldcal_G_inert*'): d=json.load(open(f)); lane[d['H']]=d
Hz=np.arange(5,25,.02)+.01
def fold(H,Y,q,n=.1,Hmin=5.,H0=22.25,Hmax=25.):
    a=(q-1)/5; y=np.log10(np.maximum(Y,1e-9)); L=np.interp(Hz,H,y); L=np.where(Hz<H[0],y[0]+(y[1]-y[0])/(H[1]-H[0])*(Hz-H[0]),L); k=(Hz>=Hmin)&(Hz<Hmax); return float(np.sum((n*a*np.log(10)*10**(a*(Hz-H0))*10**L*.02)[k]))
QQ=(2.5,2.8,3.,3.5,4.); T={}
for k,h in fits.items():
    for mm in ('','+mono'):
        hh=mono(h) if mm else h; Y=np.array([F.isoexp('G',x,hh)[0] for x in Hs]); T[k+mm]=Y*POST
        if k[0]=='A' or mm=='': print(k+mm,'exposure since 1I (au^3), H:value',{x:float('%.3g'%y) for x,y in zip(Hs,Y*POST)}); print('   lane/referee',{x:round(lane[x]['post']/y,2) for x,y in zip(Hs,Y*POST) if x in lane})
        for Hm in (5,12,17,19): print('   finds since 1I at 0.1, sizes from H %d:'%Hm,{q:round(fold(np.array(Hs),Y*POST,q,Hmin=Hm),2) for q in QQ})
print('speeds, exposure against G:',{(kin,x):round(F.isoexp(kin,x,mono(hA))[0]/F.isoexp('G',x,mono(hA))[0],2) for kin in ('young','M') for x in (18,20,22.1,24) if glob.glob(B+'/data/iso_%s_%g.npz'%(kin,x))})
z=F.isoexp('G',20,mono(hA)); print('rates of the finds at H 20, share by rate bin',N.OB.tolist(),np.round(z[1],2)); z=F.isoexp('G',22.1,mono(hA)); print('at H 22.1',np.round(z[1],2),'number of objects',z[2])
# Engelhardt et al. 2017: inert, q 3.5, H<19.1, none found -> 90% limit 0.024, exposure 2.303/0.024 = 96 au^3; PS1 Feb 2011-Jun 2013, Mt Lemmon and Catalina Feb 2005-Dec 2012
R=lambda s,x: lane[x]['rates'][s]; Hl=np.array([6,8,10,12,14,16,17,18,19,20,21.]); e=np.array([R('V703',x)*7.9+R('G96a',x)*7.9+R('PS1a',x)*2.4 for x in Hl]); e0=np.array([R('V703',x)*7.9/2.26*1+R('G96a',x)*7.9/2.26+R('PS1a',x)*2.4/.59 for x in Hl]); print('Engelhardt window, q 3.5, H<19.1: lane model %.0f au^3 (upper bound: sum of surveys), without its calibration about %.0f, printed 96'%(fold(Hl,e,3.5,1.,5.,19.1,19.1),fold(Hl,e0,3.5,1.,5.,19.1,19.1)))
eng=sum(yf.get(y,0) for y in (2010,2011,2012))+5*yf[2010]
for k in T: print('   referee %s in the same years (all surveys, 2005-2009 taken as 2010): %.0f au^3'%(k,fold(np.array(Hs),T[k]/POST*eng,3.5,1.,5.,19.1,19.1)))
np.savez(B+'/data/exposure.npz',Hs=Hs,POST=POST,PRE=PRE,**T)
