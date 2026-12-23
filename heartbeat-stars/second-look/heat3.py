"""light and heat of the companion against a tide, on the 97 inspected stars; formulas taken unchanged from an earlier program of the same search; extra column phys: the heat-only fit has a sign light and heat can have (constant part > 0, phase part below 1.6 times it). Decided before any result was seen."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from common3 import *
out={}
for i,o in D.items():
    r=R[i]; v=S.verdict(r); t,y,sec=curve(i,v['nm']); ph=((t-v['T0'])/v['P']+.5)%1-.5; q=np.ones(len(t),bool)
    for x,d,h in o['ecl']: q&=np.abs((ph-x+.5)%1-.5)>max(h,.01)+1/24/v['P']
    F=T.Fit(t[q],y[q],sec[q],r['e'],r['w']); x=(F.t-v['T0'])/v['P']; cy=np.floor(x+.5); p=x-cy; w1=F.wt[:,None]; pj=lambda B:(B*w1)-F.Q@(F.Q.T@(B*w1))
    def rs(B): B=pj(B); c=np.linalg.lstsq(B,F.r,rcond=None)[0]; e=F.r-B@c; return e@e,c
    b=np.array([np.interp(p,F.ph,a) for a in F.B]).T; r0=F.r@F.r; tide,c=rs(b); w=np.array([f(2*np.pi*k*p) for k in(1,2) for f in(np.cos,np.sin)]).T; wave,_=rs(w); nu=np.unwrap(T.kep(r['e'])[1]); rr=T.kep(r['e'])[2]; n_=np.interp(p,F.ph,nu); r2=np.interp(p,F.ph,rr**-2); hb=np.c_[b[:,0],r2,r2*np.sin(n_+F.w)]; heat,hc=rs(hb); both,_=rs(np.c_[b,r2,r2*np.sin(n_+F.w)]); n=len(F.r); g=lambda a,bb: float(np.log(a/bb)*n/6)
    out[i]=dict(n=n,tide=1-tide/r0,heat=1-heat/r0,wave=1-wave/r0,d_heat=g(heat,tide),d_wave=g(wave,tide),d_tide_over_heat=g(heat,both),phys=bool(hc[1]>0 and abs(hc[2])<1.6*hc[1]),hc=[float(z*1e6) for z in hc])
json.dump(out,open(W+'heat3.json','w'),indent=0)
for c in 'ABC':
    I=[i for i in out if C.get(i,{}).get('class')==c]; h=[i for i in I if out[i]['d_heat']<9]; print(c,len(I),'heat without tide fits as well:',len(h),'; of these with a possible sign:',sum(out[i]['phys'] for i in h),'; tide adds >= 9 over heat:',sum(out[i]['d_tide_over_heat']>=9 for i in h),'of these; waves fit as well:',sum(out[i]['d_wave']<9 for i in I),'; e<0.35 among h:',sum(D[i]['e']<.35 for i in h))
h=[i for i in out if C.get(i,{}).get('class')=='A' and out[i]['d_heat']<9]; print(' '.join(f"{C[i]['no']}({out[i]['d_heat']:.0f},{'p' if out[i]['phys'] else 'x'},{out[i]['d_tide_over_heat']:.0f})" for i in sorted(h,key=lambda i:int(C[i]['no'][1:])))); print('RESULT heat3',len(out))
