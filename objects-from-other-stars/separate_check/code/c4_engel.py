"""Engelhardt et al. 2017 in the same units: Catalina 703 and G96 with the cameras of 2005 to 2012 (8.1 and 1.2 square degrees), own overlay of the 2023 pointings scaled by area; Pan-STARRS 1 by hand. argv: the folder of this release"""
import sys,numpy as np; B=sys.argv[1]; O=B+'/separate_check/data/'; sys.path[:0]=[B+'/separate_check/code',B+'/third_program/code']; import c4_recur as R,c4_laws as L,iso_cover_get as G; cv=np.load(O+'cover.npz'); n,Lm=cv['n'],cv['L']; P=np.array(G.grid()); D3=np.radians(P); U3=np.stack([np.cos(D3[:,1])*np.cos(D3[:,0]),np.cos(D3[:,1])*np.sin(D3[:,0]),np.sin(D3[:,1])],1); rng=np.random.default_rng(5); HI=[12,14,16,17,18,19,20]
def u(X,a,s):
    r,d=np.radians(X[:,2]),np.radians(X[:,3]); k=np.empty(len(X),int); 
    for i in range(0,len(X),200000): j=slice(i,i+200000); k[j]=np.argmax(np.stack([np.cos(d[j])*np.cos(r[j]),np.cos(d[j])*np.sin(r[j]),np.sin(d[j])],1).astype('f4')@U3.T.astype('f4'),1)
    t=X[:,4].astype(int); m=np.minimum(n[k,t,a],4).astype(float); x=X[:,1]*30/s/24; T=1.25*np.log10(1+.67*x*x/(1+1.16*x)); p=.9/(1+np.exp(np.clip((X[:,0]+T+rng.normal(0,.2,len(X))-np.nan_to_num(Lm[k,t,a],nan=-99))/.2,-50,50))); q=np.where(m>=4,4*p**3*(1-p)+p**4,np.where(m==3,p**3,0)); return -np.log1p(-np.minimum(q,.999999))
Y={k:[] for k in ('703 of 2005-12','G96 of 2005-12','both','both at 1/3 follow-up loss','now: both telescopes of 2023')}
for H in HI:
    q=np.load(B+'/third_program/data/i_%g.npz'%H); X=q['X'].astype(float); J=q['J'].astype(int); st,w=float(q['st']),float(q['w']); a,b=u(X,5,3),u(X,4,2); f=lambda y:(lambda t:(np.add.at(t,J,y*st),w*(1-np.exp(-t)).sum())[1])(np.zeros(int(q['n'])))
    r=[f(.7*8.1/19.4*a),f(.7*1.2/5*b),f(.7*(8.1/19.4*a+1.2/5*b))]; r+=[r[2]*2/3,f(.7*(a+b))]
    for k,v in zip(Y,r): Y[k].append(v)
for k,v in Y.items(): print('%-32s'%k,'reach a year',{h:float('%.3g'%x) for h,x in zip(HI,v)},'| 7.9 years, q 3.5, H < 19.1: %.0f cubic au (Engelhardt, three surveys with Pan-STARRS: 96)'%(7.9*L.expect(HI,v,3.5,n=1.,lo=5.,hi=19.1,H0=19.1)))
print('RESULT engel done')
