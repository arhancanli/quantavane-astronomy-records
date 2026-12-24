"""What the multiplier 123 is, and what it should be. argv: the folder of this release"""
import sys,json,numpy as np; from scipy.optimize import brentq; B=sys.argv[1]; O=B+'/separate_check/data/'; W=B+'/third_program/data/'; sys.path.insert(0,B+'/separate_check/code'); import c4_recur as R, c4_laws as L
ne,nd=R.ne,R.nd; HI=[12,14,16,17,18,19,20,21,22.1,23,24,25]; lt=np.load(O+'lane_tables.npz'); MM,EFf=float(lt['MM']),lt['EFf']; yrs=float(lt['yrs']); print('lane: multiplier %.1f, constants ATLAS %.4f Catalina %.4f -> real visits counted as %.1f and %.1f visits, years %.2f'%(MM,*EFf,*(MM*EFf),yrs))
cv=np.load(O+'cover.npz'); n=cv['n']; sys.path.insert(0,B+'/third_program/code'); import iso_cover_get as G; dec=np.array([p[1] for p in G.grid()]); w=np.cos(np.radians(dec)); w/=w.sum(); print('nights a year with 3+ exposures, sky mean: ATLAS all units %.1f, G96 %.1f, 703 %.1f; share of nights with any Catalina visit %.3f'%((( n[:,:,:4]>=3).sum((1,2))*w).sum(),((n[:,:,4]>=3).sum(1)*w).sum(),((n[:,:,5]>=3).sum(1)*w).sum(),((n[:,:,4:]>=3).any(2).mean(1)*w).sum()),'| by hand: G96 5.0 deg2 x 200 fields x 0.55 of 365 nights / 41253 = %.1f; 703 19.4 deg2: %.1f'%(5*200*.55*365/41253,19.4*200*.55*365/41253))
lg=lambda p:-np.log1p(-np.minimum(p,.999999)); N={l:dict(np.load(O+'ln_%g.npz'%l)) for l in (19,20,21,22,23)}
def cum(J,D,y):
    o=np.lexsort((D,J)); y=y[o]; cs=np.cumsum(y); j=J[o]; f=np.r_[True,j[1:]!=j[:-1]]; b=np.maximum.accumulate(np.where(f,cs-y,-1)); r=np.empty_like(y); r[o]=cs-y-b; return r
for v in N.values(): v['s']=v['J'].astype(int),v['D'].astype(int); v['uA'],v['uK']=lg(v['A'].astype(float)),lg(v['K'].astype(float)); v['ce'],v['cd']=v['C'].astype(int)//nd%ne,v['C'].astype(int)%nd
def ps(V,om,ce,cd,D,rate=.073,lim=21.9,eff=.64):
    "Pan-STARRS 1+2 by hand: 2 telescopes x 1000 deg2 x 0.6 of the nights over 16,500 deg2 north of -45, more than 90 degrees from the Sun; no work within 5 days of full Moon"
    x=om*45/3/24; T=1.25*np.log10(1+.67*x*x/(1+1.16*x)); p=.9/(1+np.exp(np.clip((V+T-lim)/.2,-50,50))); q=4*p**3*(1-p)+p**4; age=((2459945.5+D-2460317.98)/29.530588)%1; m=(np.abs(age-.5)>.17); a=np.where(ce>=3,1.,np.where(ce==2,.4,0))*(cd>=1); return rate/.66*a*m*eff*q
def finds(v,eA,eK,pr=0): 
    U=eA*v['uA']+eK*v['uK']+(lg(ps(v['V'].astype(float),v['om'].astype(float),v['ce'],v['cd'],v['s'][1],**pr)) if pr!=0 else 0); J,D=v['s']; p=np.exp(-cum(J,D,U))*(1-np.exp(-U))*v['w23'][J]*float(v['pop'])/float(v['m']); return p.sum(),(p*v['fast'][J]).sum()
tot=lambda eA,eK,pr=0:sum(finds(N[l],eA,eK,pr)[0] for l in (19,20,21))
print('simulated finds at H 19 to 22 in 2023 (real 398) from the pointings of ATLAS and Catalina alone:'); [print('   m %6.1f: %.0f'%(m,tot(*(m*EFf)))) for m in (1,3.59,10,30,122.9,1000,1e5)]; print('   every visit worth exactly one visit (both constants 1): %.0f; 0.7: %.0f'%(tot(1,1),tot(.7,.7)))
for lim in (21.6,21.9,22.2): pr=dict(lim=lim); a=tot(.7,.7,pr); print('   constants 0.7 plus Pan-STARRS by hand, limit %.1f: %.0f'%(lim,a),'by size',[round(finds(N[l],.7,.7,pr)[0]) for l in N],'fast',[round(finds(N[l],.7,.7,pr)[1]) for l in N],'real',[int(N[l]['real23']) for l in N],'| multiplier on (0.7, 0.7) of the two alone that gives as many: %.1f'%(np.exp(brentq(lambda t:tot(.7*np.exp(t),.7*np.exp(t))-a,-3,30)) if tot(1e12,1e12)>a else np.inf))
kz=np.load(O+'recur.npz'); print('mean chance a day at more than 90 degrees from the Sun, dec -25 to 50, speed below 1 deg/day: route 2 with 123 | same with constants 0.7 + Pan-STARRS by hand | known asteroids (last-seen dates), any survey'); 
V=np.concatenate([N[l]['V'] for l in N]); om=np.concatenate([N[l]['om'] for l in N]); cat=lambda k:np.concatenate([N[l][k] for l in N]); ua,uk,ce,cd,C,D=cat('uA'),cat('uK'),cat('ce'),cat('cd'),cat('C').astype(int),cat('D').astype(int); s=(ce>=3)&(cd>=2)&(cd<=4)&(om<1); P=ps(V.astype(float),om.astype(float),ce,cd,D); kh=kz['a'][C//(ne*nd)]*kz['g'][ce]*kz['d'][cd]
for a,b in zip(R.VB[1:-1],R.VB[2:]): k=s&(V>=a)&(V<b); print('   V %.1f-%.1f  %.3f | %.3f | %.3f   (%d object-days)'%(a,b,(1-np.exp(-MM*(EFf[0]*ua[k]+EFf[1]*uk[k]))).mean(),(1-np.exp(-.7*(ua[k]+uk[k])-P[k])).mean(),(1-np.exp(-kh[k])).mean(),k.sum()))
RE={}
for nm,(eA,eK,pr) in {'lane route 2 (123)':(*(MM*EFf),0),'constants 0.7 only':(.7,.7,0),'constants 0.7 + Pan-STARRS by hand':(.7,.7,dict(lim=21.9)),'same, limit 21.6':(.7,.7,dict(lim=21.6)),'same, limit 22.2':(.7,.7,dict(lim=22.2))}.items():
    r=[]
    for H in HI:
        q=np.load(W+'i_%g.npz'%H); z=np.load(O+'li_%g.npz'%H); J=q['J'].astype(int); st=float(q['st']); C=q['C'].astype(int); u=eA*lg(z['A'].astype(float))+eK*lg(z['K'].astype(float))
        if pr!=0: X=q['X']; u=u+lg(ps(X[:,0].astype(float),X[:,1].astype(float),C//nd%ne,C%nd,X[:,4].astype(int),**pr))
        t=np.zeros(int(q['n'])); np.add.at(t,J,st*u); r.append(float(q['w'])*(1-np.exp(-t)).sum()*yrs)
    RE[nm]=r; x=[L.expect(HI,r,q,hi=23.25) for q in L.QQ]; print('REACH',nm,{h:float('%.3g'%v) for h,v in zip(HI,r)},'expected',np.round(x,2),'none',['%.2g'%L.none(v) for v in x])
json.dump(RE,open(O+'reach_123.json','w')); print('RESULT 123 done')
