# fourth explanation of the notch: a wrongly subtracted sky line (instrument width, at the sky's place) ; notch test on two other LAMOST objects; ESO control
import numpy as np,sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lines import rd,OB,C,OH,a2v
import habs as H
from scipy.optimize import least_squares
hel={'476515065':10.8,'483315065':17.3,'483415065':17.1}; rms={'476515065':.74,'483315065':.44,'483415065':.56}
vsk={o:(7966.84*(1-hel[o]/C)/(H.L0*(1+H.Z))-1)*C for o in OB}; print('sky line in the frame of the object, km/s',{o:round(v) for o,v in vsk.items()})
for m in('with','without'):
  for shape in('GG','L'):
    D=[H.load(o,m) for o in OB]; n=len(H.B0[shape]); 
    def r(q,full=False):
        out=[];A=[]
        for (v,f,e),o in zip(D,OB):
            b,na=H.model(v,q,shape,'none'); M=np.vstack([b+na,np.ones(len(v)),v/5000,np.exp(-.5*((v-vsk[o])/95.)**2)]).T/e[:,None]; c,*_=np.linalg.lstsq(M,f/e,rcond=None); N=np.linalg.inv(M.T@M); out.append(f/e-M@c); A.append((c[3],np.sqrt(N[3,3])))
        return (np.concatenate(out),A) if full else np.concatenate(out)
    g=least_squares(r,H.B0[shape]+[2.,0.],bounds=(H.BL[shape]+[0,-60],H.BU[shape]+[20,60]),x_scale=np.maximum(np.abs(H.B0[shape]+[2.,30.]),.1)); _,A=r(g.x,True)
    d0,_=H.fit(D,shape,'none'); d1,_=H.fit(D,shape,'abs'); print(m,shape,'chi2: none %.0f, sky residual %.0f (3 more), absorption %.0f (3 more); n %d'%(d0['chi2'],2*g.cost,d1['chi2'],d1['n']),'needed residual / scatter of the other 38 lines',[round(a/rms[o],1) for (a,s),o in zip(A,OB)],flush=True)
for o,z in(('281809011',.18959),('20809029',.2290)):
    w,f,iv,hd=rd(o); k0=abs(w/(1+z)-5008.24)<6; zz=(w[k0][np.argmax(f[k0])])/5008.24-1; v=(w/(1+zz)/H.L0-1)*C; k=abs(v)<1300; near=[l for l in OH if abs((a2v(l)/(1+zz)/H.L0-1)*C)<900]
    print(o,hd.get('DESIG'),'z',round(zz,4),'OH lines within 900 km/s',[(l,round((a2v(l)/(1+zz)/H.L0-1)*C)) for l in near]); print(' '.join('%.0f:%.1f%s'%(a,b,'*' if c<=0 else '') for a,b,c in zip(v[k],f[k],iv[k])))
