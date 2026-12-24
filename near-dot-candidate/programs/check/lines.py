# own reading of the three LAMOST spectra: redshift from [O III], sky lines, pixels beside narrow cores
import numpy as np, json
import os,csv
from scipy.optimize import least_squares
C=299792.458; D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','')
OB=('476515065','483315065','483415065')
def rd(o):
    d=np.genfromtxt(D+'lamost_%s.csv'%o,delimiter=',',names=True); return d['wavelength_vacuum_A'],d['flux'],d['ivar'],json.load(open(D+'lamost_headers.json'))[o]
def a2v(l): s=1e8/l**2; return l*(1+8.34254e-5+2.406147e-2/(130-s*1e-8*1e0*1e0*1.0) *0+ (6.4328e-5+2.94981e-2/(146-(1e4/l)**2)+2.5540e-4/(41-(1e4/l)**2))-8.34254e-5)
# strong OH lines, air wavelengths (Osterbrock 1996), relative strengths 
OH=[7276.405,7284.439,7316.282,7329.148,7340.885,7358.659,7369.248,7401.858,7750.640,7759.996,7780.4,7794.112,7808.467,7821.503,7841.266,7853.244,7913.708,7921.0,7949.204,7964.650,7993.332,8014.059,8025.810,8062.4,8344.602,8353.0,8382.392,8399.170,8415.231,8430.174,8452.250,8465.358,8493.389,8504.628,8761.314,8767.912,8778.333,8791.186,8827.096,8836.0,8850.0,8867.605,8885.850,8919.6]
if __name__=='__main__':
  for o in OB:
    w,f,iv,H=rd(o); print('=====',o,H['DATE-OBS'],'helio',round(H['HELIO_RV'],1))
    # [O III], Hb pixels
    for L in(5008.24,4960.295,4862.68):
        k=abs(w/1.2149-L)<13; print(L,' '.join('%.1f:%.1f%s'%(a/1.2149-L,b,'*' if c==0 else '') for a,b,c in zip(w[k],f[k],iv[k])))
    # free Gaussian fits, all pixels equal weight (masked pixels kept) then masked removed
    for use in('all','unmasked'):
        out=[]
        for L in(5008.24,4960.295,4862.68,6564.61):
            hw=14 if L<6000 else 9; x=w/1.2149; k=(abs(x-L)<hw)&((iv>0)|(use=='all'))
            if k.sum()<8: out.append((L,'few pixels')); continue
            X,Y=x[k],f[k]; g=lambda p:(p[0]+p[1]*(X-L)+p[2]*np.exp(-.5*((X-p[3])/p[4])**2)-Y)
            best=min((least_squares(g,[np.median(Y),0,Y.max(),L+d,1.8],bounds=([-50,-9,0,L-6,.7],[90,9,900,L+6,4.5])) for d in(-1,0,1)),key=lambda r:r.cost); p=best.x
            out.append((round(L),'z=%.5f'%(1.2149*p[3]/L-1),'fwhm %.0f km/s'%(2.355*p[4]/L*C),'flux %.1f'%(p[2]*p[4]*2.5066*1.2149)))
        print(use,out)
    # where are the noise peaks (sky) near the dip, and the solution offset from all OH lines
    sg=np.where(iv>0,1/np.sqrt(np.maximum(iv,1e-9)),np.nan); off=[]
    for l in OH:
        v=a2v(l); k=(abs(w-v)<4.5)&(iv>0)
        if k.sum()>=4:
            q=sg[k]**2-np.nanmin(sg[k]**2); off.append(np.sum(w[k]*q)/q.sum()-v)
    print('noise peak minus vacuum OH wavelength: median %.2f A of %d; '%(np.median(off),len(off)),'7964.65 air = %.2f vacuum'%a2v(7964.65)); k=abs(w-7966.8)<9; print('noise near dip',' '.join('%.1f:%.2f'%(a,b) for a,b in zip(w[k],sg[k])))
    # residual at every OH line in units of its own noise, matched filter with an instrument profile
    r=w/1.2149; res=[]
    for l in OH:
        v=a2v(l)+np.median(off); 
        if 7925<v<8030: continue
        k=(abs(w-v)<20)&(iv>0); 
        if k.sum()<14: continue
        P=np.exp(-.5*((w[k]-v)/2.0)**2); A=np.vstack([P,np.ones(k.sum()),w[k]-v]).T; W=iv[k]; N=np.linalg.inv(A.T@(A*W[:,None])); c=N@(A.T@(W*f[k])); pk=np.nanmax(sg[abs(w-v)<3]); base=np.nanmedian(sg[abs(w-v)<20]); res.append((l,c[0],np.sqrt(N[0,0]),pk))
    R=np.array(res); print('OH residuals n=%d: rms %.2f units, max |r| %.2f, rms in sigma %.2f, max sigma %.1f; among lines with noise >= 0.6 of the dip line: '%(len(R),R[:,1].std(),abs(R[:,1]).max(),np.sqrt(np.mean((R[:,1]/R[:,2])**2)),abs(R[:,1]/R[:,2]).max()),[(round(a),round(b,2),round(d,2)) for a,b,c,d in R if d>=.6*np.nanmax(sg[abs(w-7966.8)<3])][:9])
