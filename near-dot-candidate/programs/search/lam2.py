import numpy as np,sys,json; from astropy.io import fits; from scipy.optimize import curve_fit
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def rd(o):
    h=fits.open(f'sharp/spec-{o}.fits.gz'); d=h[1].data; H=h[0].header; g=lambda k: np.ravel(d[k]).astype(float); m=g('ORMASK') if 'ORMASK' in d.names else 0*g('FLUX'); a=g('ANDMASK') if 'ANDMASK' in d.names else 0*m
    return g('WAVELENGTH'),g('FLUX'),g('IVAR'),a,m,H
if __name__=='__main__':
    O=sys.argv[2].split(','); z=float(sys.argv[3]); f,ax=plt.subplots(len(O),3,figsize=(17,3.3*len(O)),squeeze=False)
    for i,o in enumerate(O):
        w,fl,iv,a,m,H=rd(o); r=w/(1+z)
        if i==0: print({k:H.get(k) for k in('DATE-OBS','SNRG','SNRR','SNRI','SNRZ','Z','CLASS','EXPTIME')})
        for j,(lo,hi) in enumerate(((4780,5060),(6350,6790),(4300,7200))):
            k=(r>lo)&(r<hi); ax[i,j].plot(r[k],fl[k],lw=.8,drawstyle='steps-mid'); b=k&(iv<=0); ax[i,j].plot(r[b],fl[b],'r.',ms=4); y=fl[k&(iv>0)]; ax[i,j].set_ylim(np.percentile(y,1)-.5,np.percentile(y,99.8)*1.15); ax[i,j].set_title(o)
            for L in (4862.7,4960.3,5008.2,6549.9,6564.6,6585.3,6718,6732,5877): 
                if lo<L<hi: ax[i,j].axvline(L,c='.6',lw=.5)
    plt.tight_layout(); plt.savefig(sys.argv[1],dpi=62)
