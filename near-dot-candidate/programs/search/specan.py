"""one sharp spectrum -> slopes, H-alpha width, blue-side absorption, Balmer decrement, [N II], [Ne V]. f_lam, vacuum wavelengths, z known."""
import numpy as np, sys, json, glob, os
from scipy.optimize import least_squares
C=299792.458; V=dict(ha=6564.61,hb=4862.68,o3=5008.24,o3b=4960.30,n2=6585.27,n2b=6549.85,nev=3426.85,o2=3728.8)
kk=lambda w: 2.74*(5500/w)**1.4
def slope(r,f,iv,a,b):
    # power law f_lam = r**beta over [a,b] rest, lines masked
    m=(r>a)&(r<b)&(iv>0)
    for l,d in((3728,25),(3869,20),(3968,20),(4102,45),(4341,60),(4363,20),(4686,30),(4863,90),(4960,20),(5008,25),(5877,60),(6300,20),(6564,190),(6725,30),(3426,20),(7136,20)): m&=abs(r-l)>d
    if m.sum()<40: return np.nan,np.nan
    n=max(6,int((b-a)/60)); e=np.linspace(a,b,n+1); x=[];y=[];s=[]
    for i in range(n):
        k=m&(r>=e[i])&(r<e[i+1])
        if k.sum()>15: x.append(np.log(r[k].mean()/5000)); y.append(np.median(f[k])); s.append(1.25*np.std(f[k])/np.sqrt(k.sum()))
    x,y,s=map(np.array,(x,y,s)); 
    if len(x)<3: return np.nan,np.nan
    y0=max(np.median(y),1e-9); g=lambda p: (p[0]*np.exp(p[1]*x)-y)/np.maximum(s,.03*y0)
    q=least_squares(g,(y0,0.)); J=np.linalg.pinv(q.jac.T@q.jac); return float(q.x[1]),float(np.sqrt(J[1,1]*max(1,2*q.cost/max(1,len(x)-2))))
def ha(r,f,iv,lo=6330,hi=6790):
    k=(r>lo)&(r<hi)&(iv>0)
    if k.sum()<120: return {}
    x=r[k];y=f[k];e=1/np.sqrt(iv[k]); ct=(x<6400)|(x>6750); 
    if ct.sum()<20: return {}
    pc=np.polyfit(x[ct],y[ct],1); s=np.std(y[ct]-np.polyval(pc,x[ct])); e=e*max(1,s/np.median(e[ct])); G=lambda c,q: np.exp(-.5*((x-c)/q)**2); pk=max(np.max(y)-np.polyval(pc,6564),1e-6)
    def mod(p,ab):
        b=p[0]+p[1]*(x-6565)/100+p[2]*G(p[3],p[4])+p[5]*G(p[3],p[6])
        if ab: b=b*np.exp(-p[11]*G(p[12],p[13]))
        n=p[7]*(G(V['ha']+p[8],p[9])); return b+n+p[10]*(G(V['n2']+p[8],p[9])+G(V['n2b']+p[8],p[9])/2.96)
    O={}
    for ab in(0,1):
        best=None
        for s1,s2 in((35,14),(60,25)):
            for a0 in(((-6.,2.),(2.5,2.)) if ab else (0,)):
                c0=np.polyval(pc,6565); p0=[c0,pc[0]*100,pk*.4,6564.6,s1,pk*.4,s2,pk*.3,0,2.2,pk*.05]+([.6,6564.6+a0[0],a0[1]] if ab else []); L=[-9e9,-9e9,0,6545,16,0,8,0,-4,1.,0]+([0,6538,1.] if ab else []); U=[9e9,9e9,9e9,6585,170,9e9,60,9e9,4,7.,9e9]+([12,6580,9] if ab else [])
                try: q=least_squares(lambda p:(mod(p,ab)-y)/e,np.clip(p0,np.array(L)+1e-7,np.array(U)-1e-7),bounds=(L,U),x_scale='jac',max_nfev=400)
                except Exception: continue
                if best is None or q.cost<best.cost: best=q
        O[ab]=best
    if O[0] is None or O[1] is None: return {}
    p=O[1].x if O[0].cost-O[1].cost>12 else O[0].x; xx=np.linspace(lo,hi,9000); g=lambda c,s: np.exp(-.5*((xx-c)/s)**2); br=p[2]*g(p[3],p[4])+p[5]*g(p[3],p[6]); h=xx[br>.5*br.max()]; tz=np.trapezoid; cont=p[0]+p[1]*(xx-6565)/100; na=p[7]*g(6564.6,p[9]); ni=p[10]*g(6585.3,p[9])*1.34; a=O[1].x; t=np.exp(-a[11]*g(a[12],a[13]))
    return dict(fwhm=float((h[-1]-h[0])/6564.6*C),flux_broad=float(tz(br,xx)),flux_narrow=float(tz(na,xx)),n2_ha=float(tz(ni,xx)/max(tz(na,xx),1e-9)),n2_all=float(tz(ni,xx)/max(tz(br+na,xx),1e-9)),ew=float(tz(br+na,xx)/np.interp(6564.6,xx,cont)),dchi=float(2*(O[0].cost-O[1].cost)),vabs=float((a[12]-6564.61)/6564.61*C),ewabs=float(tz(1-t,xx)),chi=float(2*O[1].cost/len(x)),sig_abs=float(a[13]/6564.6*C),npix=int(len(x)))
def flux(r,f,iv,c,d,bl,br):
    k=(abs(r-c)<d)&(iv>0); b=((r>bl[0])&(r<bl[1])|(r>br[0])&(r<br[1]))&(iv>0)
    if k.sum()<10 or b.sum()<20: return np.nan,np.nan
    dr=np.gradient(r); q=np.polyfit(r[b],f[b],1); s=np.std(f[b]-np.polyval(q,r[b])); return float(np.sum((f-np.polyval(q,r))[k]*dr[k])),float(s*np.sqrt(np.sum(dr[k]**2)))
def analyse(w,f,iv,z,ebv=0.):
    d=10**(.4*ebv*kk(w)); f=f*d; iv=iv/d**2; r=w/(1+z); o=dict(z=z); 
    o['b_uv'],o['b_uv_e']=slope(r,f,iv,max(r[iv>0].min()+30,2700),3700); o['b_opt'],o['b_opt_e']=slope(r,f,iv,4050,6900); o.update(ha(r,f,iv))
    h,he=flux(r,f,iv,4862.7,62,(4700,4790),(5030,5120)); o['hb'],o['hb_e']=h,he
    if 'flux_broad' in o and h==h: H=o['flux_broad']+o['flux_narrow']; o['dec']=H/h if h>0 else np.inf; o['dec_min']=H/(max(h,0)+2*he)
    t,te=flux(r,f,iv,5008.2,14,(5030,5120),(5030,5120)); o['o3_sn']=t/te if te else np.nan; o['o3_hb']=t/h if h>0 else np.nan
    n,ne=flux(r,f,iv,3426.9,14,(3380,3408),(3445,3480)); o['nev_sn']=n/ne if ne==ne and ne>0 else np.nan; return o
def verdict(o):
    if 'ew' not in o: return 'no H-alpha in range'
    ab=o['dchi']>25 and .4<o['ewabs']<40 and -900<o['vabs']<500 and 40<o['sig_abs']<380; o['absorb']=bool(ab)
    v=(o['b_uv']<0 and o['b_opt']>0 and o['b_uv']<o['b_opt']-1) if o['b_uv']==o['b_uv'] else None; o['vshape']=v
    return ('absorption ' if ab else '')+('V ' if v else '')+('steep Balmer ' if o.get('dec_min',0)>=7 else '')+('redopt ' if o['b_opt']>0 else '')+('NII ' if o['n2_all']>.12 else '')+('NeV ' if o['nev_sn']>4 else '')
