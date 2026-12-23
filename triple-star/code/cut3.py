"""own 3x3 aperture photometry from the TESScut pixels; inner depth measured in the same aperture"""
import numpy as np,sys,json; sys.path.insert(0,'code'); from pix import cut; from common import *
I=json.load(open('data/inner_421.json')); P,T0=I['P'],I['T0']; ph=lambda t:(t-T0+P/2)%P-P/2; o={}
for s in (65,101,38,13):
    t,f,q,w=cut(s); g=np.isfinite(t)&(q==0)&np.isfinite(f).all((1,2)); t,f=t[g],f[g]; k=np.argsort(np.median(f,0).ravel())[:60]; b=np.median(f.reshape(len(f),-1)[:,k],axis=1); y=(f-b[:,None,None])[:,6:9,6:9].sum((1,2)); y/=np.median(y); D=[]
    for n in range(-650,460):
        c=T0+n*P
        if min(abs(c-x) for x in (3094.65,4103.66))<.6: continue
        i=np.abs(t-c)<.07; u=(np.abs(t-c)>.115)&(np.abs(t-c)<.2)
        if i.sum()*np.median(np.diff(t))>.1 and u.sum()>4: D.append(1-np.median(y[i])/np.median(y[u]))
    o[f't{s}'],o[f'f{s}'],o[f'd{s}']=t,y,np.median(D); print(s,'inner depth in 3x3',round(np.median(D),4),'+-',round(np.std(D)/np.sqrt(len(D)),4),len(D))
np.savez('data/cut3.npz',**o)
