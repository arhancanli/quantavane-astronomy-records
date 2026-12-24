"""Final numbers of RULE2.md (Q4, Q5) from data/fitout.npz. argv: own folder"""
import sys,json,os,csv,numpy as np; from scipy.stats import norm,poisson; from scipy.optimize import brentq
W=sys.argv[1]; d=np.load(W+'/data/fitout.npz'); H=d['HI'].astype(float); hit=d['hit']; QQ=(2.5,2.8,3.,3.5,4.); DORSEY={2.5:514,2.8:244,3.:168,3.5:87.1,4.:58.6}
YRS1=8.92; ENG=float(os.environ.get('ENG','0'))   # reference years 2025-26 since 19 Oct 2017, from yearly finds H 21 to 25 (second program)
LO,HI_=5.25,23.25   # law from H_r 5 to 23 (Amendment 5), V = r + 0.25
Hz=np.arange(5,25,.01)+.005
def fold(Y,q,n=.1,Hm=LO,Hx=HI_,H0=22.25):
    a=(q-1)/5; y=np.log10(np.maximum(Y,1e-9)); L=np.interp(Hz,H,y); L=np.where(Hz<H[0],y[0]+(y[1]-y[0])/(H[1]-H[0])*(Hz-H[0]),L); k=(Hz>=Hm)&(Hz<Hx); return float(np.sum((n*a*np.log(10)*10**(a*(Hz-H0))*10**L*.01)[k]))
own={12:('19-22',),14:('19-22',),16:('19-22',),17:('19-22',),18:('19-22',),19:('19-22','20-23'),20:('19-22','20-23'),21:('20-23','21-24'),22.1:('21-24','22-25'),23:('22-25',),24:('22-25','22-28'),25:('22-28',)}
def run(name,PK,PC,PR,P2):
    print('=====',name)
    gm=lambda pre,i,x:np.exp(np.mean([np.log(d[pre+k][i]) for k in own[float(x) if x%1 else int(x)]]))
    C0=np.array([gm(PK,i,x) for i,x in enumerate(H)])*YRS1; cor=np.array([gm(PC,i,x) for i,x in enumerate(H)])   # fitted / true reach in the closure test
    sp=np.array([max(d[PK+k][i]/d[PC+k][i] for k in own[float(x) if x%1 else int(x)])/min(d[PK+k][i]/d[PC+k][i] for k in own[float(x) if x%1 else int(x)]) for i,x in enumerate(H)]); known=(hit>11)&(sp<1.3)
    print('composite of the repaired second program since 1I (E1 before correction)',{h:float('%.3g'%v) for h,v in zip(H,C0)}); print('closure, fitted/true',{h:round(float(v),2) for h,v in zip(H,cor)}); print('neighbouring fits differ by',np.round(sp,2),'simulated finds',hit,'known to 30 percent',known)
    f=np.where(known,cor,1.); E1=C0/f; E2=d[P2]; R=np.sqrt(E1*E2); print('E1 corrected',{h:float('%.3g'%v) for h,v in zip(H,E1)}); print('E2 real pointings of ATLAS and Catalina, scaled',{h:float('%.3g'%v) for h,v in zip(H,E2)}); print('final reach',{h:float('%.3g'%v) for h,v in zip(H,R)})
    fits={k[len(PK):]:d[k]*YRS1/np.where(known,d[PC+k[len(PK):]],1.) for k in d.files if k.startswith(PK)}; fin={q:fold(R,q) for q in QQ}
    al={k:[np.log(fold(v,q)/fin[q]) for q in QQ] for k,v in {**fits,'E2':E2}.items()}; rms=float(np.sqrt(np.mean([x*x for v in al.values() for x in v]))); half=max(abs(np.log(fold(E1,q)/fold(E2,q)))/2 for q in QQ)
    expl=os.environ.get('EXPLAINED')=='1'; err=max(1.35,np.exp(rms),np.exp(half),1. if expl else 1.65); print('error of the reach: rms over fits and routes %.2f, half distance of the routes %.2f, mismatch explained: %s -> factor %.2f'%(np.exp(rms),np.exp(half),expl,err))
    s=np.log(err); u=(np.arange(4000)+.5)/4000; z=np.exp(s*norm.ppf(u)); PP=lambda x,k:float(np.mean(poisson.cdf(k,x*z))); lim=lambda ex,k=0,p=.05:.1*brentq(lambda t:PP(ex*t,k)-p,1e-4,500)
    rows=[]; print('q | all inert: expected (68%), none | active above 2 km: expected, none | active above 0.8 km: expected, none | two or fewer of any kind | density limit 95% | Rubin ten years at the limit | printed at 0.1')
    for q in QQ:
        x,x17,x19=fold(R,q),fold(R,q,Hm=17.),fold(R,q,Hm=19.); l=lim(x); r=dict(q=q,expected=x,low=x/err,high=x*err,none=PP(x,0),expected_active_above_2km=x17,none_active_above_2km=PP(x17,0),expected_active_above_08km=x19,none_active_above_08km=PP(x19,0),two_or_fewer=PP(x,2),limit95=l,limit95_active_above_2km=lim(x17),limit95_active_above_08km=lim(x19),rubin_limit=l*DORSEY[q],rubin_printed=.1*DORSEY[q],rubin_printed_024=.24*DORSEY[q],route1=fold(E1,q),route2=fold(E2,q),atlas_alone=fold(d[PR+'ATLAS']*float(d['yrs']),q),catalina_alone=fold(d[PR+'Catalina']*float(d['yrs']),q),from_H17_to_22=fold(R,q,Hm=17.,Hx=22.),fits_min=min(fold(v,q) for v in fits.values()),fits_max=max(fold(v,q) for v in fits.values()))
        rows.append(r); print('%.1f | %.2f (%.2f-%.2f) %.2g | %.2f %.2g | %.2f %.2g | %.2g | %.3f (%.3f, %.3f) | %.1f | %.1f | routes %.2f %.2f'%(q,x,r['low'],r['high'],r['none'],x17,r['none_active_above_2km'],x19,r['none_active_above_08km'],r['two_or_fewer'],l,r['limit95_active_above_2km'],r['limit95_active_above_08km'],r['rubin_limit'],r['rubin_printed'],r['route1'],r['route2']))
    g=np.linspace(2.5,4.5,201); p0=np.array([PP(fold(R,q),0) for q in g]); p2=np.array([PP(fold(R,q),2) for q in g]); p17=np.array([PP(fold(R,q,Hm=17.),0) for q in g]); p19=np.array([PP(fold(R,q,Hm=19.),0) for q in g])
    cross=lambda p:[round(float(np.interp(0,[p[i]-.05,p[i+1]-.05] if p[i]<p[i+1] else [p[i+1]-.05,p[i]-.05],[g[i],g[i+1]] if p[i]<p[i+1] else [g[i+1],g[i]])),2) for i in range(len(g)-1) if (p[i]-.05)*(p[i+1]-.05)<0]
    print('slope where the chance is 0.05: none inert',cross(p0),'highest',round(p0.max(),3),'| two or fewer',cross(p2),'| none, active above 2 km',cross(p17),'highest',round(p17.max(),3),'| above 0.8 km',cross(p19),'highest',round(p19.max(),3))
    i=list(H).index(22.1); print('1I size: exposure since 1I %.2f; chance of none at 0.2: %.2f, at 0.1: %.2f'%(R[i],PP(.2*R[i],0),PP(.1*R[i],0)))
    yf=json.load(open(W+'/data/yearfactors.json')) if os.path.exists(W+'/data/yearfactors.json') else None
    eg=None
    if yf: e=sum(yf[k] for k in ('2010','2011','2012'))+5*yf['2010']; eg=[fold(v/YRS1*e,3.5,1.,5.,19.1,19.1) for v in (R,C0,E1,E2)]; print('Engelhardt window (Feb 2005 to 2013, H<19.1, q 3.5): this paper %.0f, E1 uncorrected %.0f, E1 corrected %.0f, E2 %.0f au^3; printed 96'%tuple(eg))
    return dict(rows=rows,err=err,rms=float(np.exp(rms)),half=float(np.exp(half)),H=list(H),R=list(R),E1=list(E1),C0=list(C0),E2=list(E2),cor=list(cor),known=[bool(x) for x in known],g=list(g),p0=list(p0),p2=list(p2),p17=list(p17),p19=list(p19),cross0=cross(p0),cross2=cross(p2),cross17=cross(p17),cross19=cross(p19),fits={k:list(v) for k,v in fits.items()},I1=float(R[i]),none02=PP(.2*R[i],0),none01=PP(.1*R[i],0),engel=eg)
    
out=dict(main=run('MAIN (Amendments 2 to 4): fast asteroids; pointings scaled so that all finds at H 19 to 22 come right','kf_','cf_','rf_','E2g'),
 amendment3=run('LOWER VARIANT (Amendment 3)','kf_','cf_','rf_','E2f'),amendment2=run('VARIANT (Amendment 2, linear scaling)','kf_','cf_','rf_','E2lin'),frozen=run('AS FIRST FROZEN (with Amendment 1)','k_','c_','r_','E2'))
json.dump(out,open(W+'/data/final.json','w')); print('RESULT final done')
