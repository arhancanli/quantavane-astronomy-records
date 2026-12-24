import numpy as np,sys,json; from scipy.optimize import least_squares
from lam2 import rd
C=299792.458
def go(o,z0,lo=6380,hi=6750):
    w,fl,iv,a,m,H=rd(o); zo=None
    # redshift from [O III] 5008/4960
    for L in(5008.24,4960.30):
        r=w/(1+z0); k=(r>L-12)&(r<L+12)&(iv>0); 
        if k.sum()>8:
            y=fl[k]-np.median(fl[(r>L-60)&(r<L+60)&(iv>0)]); p=np.clip(y,0,None); print(o,'line %.0f'%L,'centroid z=%.5f'%(np.sum(p*w[k])/p.sum()/L-1),'S/N %.0f'%(y.sum()/np.sqrt((1/iv[k]).sum())),'usable pixels %d of %d'%(k.sum(),((r>L-12)&(r<L+12)).sum()))
    r=w/(1+z0); k=(r>lo)&(r<hi)&(iv>0); x=r[k]; y=fl[k]; e=1/np.sqrt(iv[k]); cont=(abs(x-6480)<70)&(x<6500)|(x>6650); s=np.std(y[cont]-np.polyval(np.polyfit(x[cont],y[cont],1),x[cont])); e*=max(1,s/np.median(e[cont])); G=lambda c,q: np.exp(-.5*((x-c)/q)**2)
    def mod(p,ab): 
        b=p[0]+p[1]*(x-6565)/100+p[2]*G(p[3],p[4])+p[5]*G(p[3],p[6])
        if ab: b=b*np.exp(-abs(p[10])*G(p[11],p[12]))
        return b+p[7]*G(p[8],p[9])
    out={}
    for ab in(0,1):
        best=None
        for q in(6563,6566):
            for tau in((1.,3.) if ab else (0,)):
                p0=[np.median(y[cont]),0,np.max(y)*.3,q,28,np.max(y)*.4,9,np.max(y)*.5,6564.6,2.]+([tau,6557.5,2.5] if ab else []); L=[-9,-9,0,6550,14,0,4,0,6560,1.3]+([0,6545,1.2] if ab else []); U=[99,99,1e4,6580,120,1e4,14,1e4,6569,4]+([30,6562,8] if ab else [])
                f=least_squares(lambda p:(mod(p,ab)-y)/e,np.clip(p0,np.array(L)+1e-6,np.array(U)-1e-6),bounds=(L,U)); 
                if best is None or f.cost<best.cost: best=f
        out[ab]=best
    p=out[1].x; q0,q1=2*out[0].cost,2*out[1].cost; xx=np.linspace(6400,6740,6000); g=lambda c,s: np.exp(-.5*((xx-c)/s)**2); br=p[2]*g(p[3],p[4])+p[5]*g(p[3],p[6]); hw=xx[br>br.max()/2]; t=np.exp(-abs(p[10])*g(p[11],p[12])); ct=p[0]+p[1]*(xx-6565)/100
    J=out[1].jac; cov=np.linalg.pinv(J.T@J); se=np.sqrt(np.diag(cov)); ew=np.trapezoid(1-t,xx); ha=np.trapezoid(br+p[7]*g(p[8],p[9]),xx)/np.interp(6565,xx,ct)
    res=dict(o=o,npix=len(x),chi0=q0,chi1=q1,dchi=q0-q1,fwhm_broad=float((hw[-1]-hw[0])/6564.6*C),v_abs=float((p[11]-6564.6)/6564.6*C),ev=float(se[11]/6564.6*C),sig_abs=float(p[12]/6564.6*C),tau=float(p[10]),ew_abs=float(ew),ew_ha=float(ha),n2=None)
    k2=abs(x-6585.3)<5; res['n2_resid_sigma']=float(((y-mod(p,1))[k2]/e[k2]).sum()/np.sqrt(k2.sum())); res['s2_sigma']=float(((y-mod(p,1))[abs(x-6725)<12]/e[abs(x-6725)<12]).sum()/np.sqrt((abs(x-6725)<12).sum()))
    # second way, no model: blue side against its mirror image about the systemic wavelength
    B=(x>6554.5)&(x<6561); mi=np.interp(2*6564.6-x[B],x,y); em=np.interp(2*6564.6-x[B],x,e); c0=np.polyval(np.polyfit(x[cont],y[cont],1),x[B]); res['mirror']=float(np.mean(y[B]-c0)/np.mean(mi-c0)); B2=(x>6538)&(x<6549); mi2=np.interp(2*6564.6-x[B2],x,y); c2=np.polyval(np.polyfit(x[cont],y[cont],1),x[B2]); res['mirror_outer']=float(np.mean(y[B2]-c2)/np.mean(mi2-c2))
    return res,(x,y,e,mod(p,1),mod(out[0].x,0))
if __name__=='__main__':
    T=[]
    for o in sys.argv[2].split(','): r,_=go(o,float(sys.argv[1])); T.append(r); print({k:(round(v,2) if isinstance(v,float) else v) for k,v in r.items()})
    json.dump(T,open('sharp/fit_%s.json'%sys.argv[2].split(',')[0],'w'))
