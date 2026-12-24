# own fit of H-alpha: narrow + broad (4 shapes), three explanations of the blue notch: none / [N II] / absorption; with and without masked pixels
import numpy as np, json, sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lines import rd,OB,C
from scipy.optimize import least_squares
Z=0.21490; L0=6564.61; vs=1.0
def prof(v,shape,p):
    if shape=='G': return np.exp(-.5*((v-p[0])/p[1])**2)
    if shape=='GG': return (1-p[2])*np.exp(-.5*((v-p[0])/p[1])**2)+p[2]*np.exp(-.5*((v-p[0])/(p[1]*p[3]))**2)
    if shape=='L': return 1/(1+((v-p[0])/p[1])**2)
    if shape=='E': return np.exp(-abs(v-p[0])/p[1])
B0={'G':[0,900],'GG':[0,500,.4,3.],'L':[0,700],'E':[0,700]}; BL={'G':[-600,250],'GG':[-600,250,.02,1.5],'L':[-600,200],'E':[-600,200]}; BU={'G':[600,3000],'GG':[600,1800,.9,8],'L':[600,3000],'E':[600,3000]}
vf=np.arange(-9000,9001,20.)
def load(o,masked):
    w,f,iv,H=rd(o); v=(w/(1+Z)/L0-1)*C; k=(abs(v)<7500); w,f,iv,v=w[k],f[k],iv[k],v[k]; e=np.where(iv>0,1/np.sqrt(np.maximum(iv,1e-9)),np.nan); c=(abs(v)>4500)&(iv>0); s=1.4826*np.median(abs(f[c]-np.median(f[c]))); e=np.maximum(e,s*.8)
    bad=iv<=0; core=bad&(abs(v)<1100); other=bad&~core
    sky=np.nanmax(e[(v>-500)&(v<-200)]) 
    if masked=='with': e[core]=np.hypot(sky*.6,.06*f[core]); use=~other
    else: use=~bad
    if masked=='nosky': use=~bad&~((v>-420)&(v<-280))
    return v[use],f[use],e[use]
def model(v,q,shape,kind,sig=95.):
    n=len(B0[shape]); b=prof(vf,shape,q[:n]); na=q[n]*np.exp(-.5*((vf-q[n+1])/20)**2)*sig/20.   # narrow line unresolved
    if kind=='abs': b=b*np.exp(-q[n+2]*np.exp(-.5*((vf-q[n+3])/q[n+4])**2))
    if kind=='nii':
        for L,r in((6549.86,1/2.96),(6585.27,1.)): na=na+q[n+2]*r*np.exp(-.5*((vf-q[n+1]-(L/L0-1)*C)/20)**2)*sig/20.
    kx=np.arange(-600,601,20.); K=np.exp(-.5*(kx/sig)**2); K/=K.sum(); return np.interp(v,vf,np.convolve(b,K,'same')),np.interp(v,vf,np.convolve(na,K,'same'))
def fit(D,shape,kind,sig=95.):
    n=len(B0[shape]); best=None
    X={'none':[[]],'nii':[[.2]],'abs':[[1.5,-300,90],[4,-300,60],[1.,-200,150]]}[kind]; xl={'none':[],'nii':[0],'abs':[0,-700,20]}[kind]; xu={'none':[],'nii':[9],'abs':[60,150,400]}[kind]
    def r(q,full=False):
        out=[]; A=[]; 
        for v,f,e in D:
            b,na=model(v,q,shape,kind,sig); M=np.vstack([b+na,np.ones(len(v)),v/5000]).T/e[:,None]; c,*_=np.linalg.lstsq(M,f/e,rcond=None); out.append(f/e-M@c); A.append(c)
        return (np.concatenate(out),A) if full else np.concatenate(out)
    for x in X:
        g=least_squares(r,B0[shape]+[2.,0.]+x,bounds=(BL[shape]+[0,-60]+xl,BU[shape]+[20,60]+xu),x_scale=np.maximum(np.abs(B0[shape]+[2.,30.]+x),.1))
        if best is None or g.cost<best.cost: best=g
    q=best.x; b=prof(vf,shape,q[:n]); hw=vf[b>.5*b.max()]; _,A=r(q,True); d=dict(shape=shape,kind=kind,chi2=2*best.cost,n=len(best.fun),fwhm=hw[-1]-hw[0],vb=q[0],par=[round(float(t),2) for t in q],amp=[[round(float(t),2) for t in a] for a in A])
    if kind=='abs':
        t=np.exp(-q[n+2]*np.exp(-.5*((vf-q[n+3])/q[n+4])**2)); d['vabs']=q[n+3]; d['EWabs_A']=float(np.sum(1-t)*20/C*L0); J=best.jac; 
        try: d['ev']=float(np.sqrt(np.linalg.inv(J.T@J)[n+3,n+3]))
        except Exception: d['ev']=None
    if kind=='nii': d['nii6585/Ha_narrow']=q[n+2]/q[n]
    ba=b*(np.exp(-q[n+2]*np.exp(-.5*((vf-q[n+3])/q[n+4])**2)) if kind=='abs' else 1); d['EW_Ha']=[float((np.sum(ba)*20+q[n]*95*2.5066)/C*L0*a[0]/a[1]) for a in A]; d['narrow/broad']=float(q[n]*95*2.5066/(ba.sum()*20))
    return d,q
if __name__=='__main__':
    R=[]
    for m in('without','with','nosky'):
        D=[load(o,m) for o in OB]
        for s in('G','GG','L','E'):
            c={}
            for k in('none','nii','abs'):
                d,q=fit(D,s,k); d['masked']=m; c[k]=d; R.append(d)
            a=c['abs']; print(m,s,'n=%d chi2 none %.0f nii %.0f abs %.0f | v_abs %.0f+-%s EWabs %.1f A tau %.1f sig %.0f | FWHM %.0f (none %.0f) vb %.0f | n/b %.2f EW %s nii %.2f'%(a['n'],c['none']['chi2'],c['nii']['chi2'],a['chi2'],a['vabs'],a['ev'] and round(a['ev']),a['EWabs_A'],a['par'][-3],a['par'][-1],a['fwhm'],c['none']['fwhm'],a['vb'],a['narrow/broad'],[round(t) for t in a['EW_Ha']],c['nii']['nii6585/Ha_narrow']),flush=True)
    for m in('without','with'):
        for o in OB:
            c={k:fit([load(o,m)],'GG',k)[0] for k in('none','nii','abs')}; a=c['abs']; print(o,m,'GG chi2 none %.0f nii %.0f abs %.0f n %d v_abs %.0f+-%s EWabs %.1f fwhm %.0f'%(c['none']['chi2'],c['nii']['chi2'],a['chi2'],a['n'],a['vabs'],a['ev'] and round(a['ev']),a['EWabs_A'],a['fwhm']),flush=True)
    json.dump(R,open(__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../../tables/fits_halpha.json','w'))
