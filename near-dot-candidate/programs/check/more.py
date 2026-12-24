# [N II] limit with the absorption in the model; H-beta with the H-alpha shape; line ratios; dip per exposure; notch test on two other LAMOST objects
import numpy as np,sys,os
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lines import rd,OB,C
import habs as H
Z=.2149; L0=6564.61
for shape in('GG','L','E'):
    D=[H.load(o,'with') for o in OB]; d,q=H.fit(D,shape,'abs'); n=len(H.B0[shape]); sig=95.
    kx=np.arange(-600,601,20.); K=np.exp(-.5*(kx/sig)**2); K/=K.sum(); vf=H.vf
    def comp(q): 
        b=H.prof(vf,shape,q[:n])*np.exp(-q[n+2]*np.exp(-.5*((vf-q[n+3])/q[n+4])**2)); b0=H.prof(vf,shape,q[:n]); na=lambda dv: np.exp(-.5*((vf-q[n+1]-dv)/20)**2)*sig/20.
        c=lambda y: np.convolve(y,K,'same'); return c(b),c(na(0)),c(na((6549.86/L0-1)*C)/2.96+na((6585.27/L0-1)*C)),c(b0)
    b,na,nii,b0=comp(q); r=[]
    for (v,f,e),o in zip(D,OB):
        M=np.vstack([np.interp(v,vf,x) for x in(b,na,nii)]+[np.ones(len(v)),v/5000]).T/e[:,None]; N=np.linalg.inv(M.T@M); c=N@(M.T@(f/e)); s=np.sqrt(np.diag(N))*max(1,np.sqrt(np.sum((f/e-M@c)**2)/len(v))); r.append((c,s))
        # H-beta and [O III] with the same shape, scale of narrow and broad free
        w,fl,iv,_=rd(o); vb=(w/(1+Z)/4862.68-1)*C; k=(abs(vb)<4200)&(iv>0); A=np.vstack([np.interp(vb[k],vf,b),np.interp(vb[k],vf,na),np.ones(k.sum()),vb[k]/5000]).T; er=1/np.sqrt(iv[k]); 
        Nb=np.linalg.inv((A/er[:,None]).T@(A/er[:,None])); cb=Nb@((A/er[:,None]).T@(fl[k]/er)); sc=max(1,np.sqrt(np.mean(((fl[k]-A@cb)/er)**2))); sb=np.sqrt(np.diag(Nb))*sc
        x=w/(1+Z); ko=(abs(x-5008.24)<5); kc=((abs(x-5030)<12)|(abs(x-4985)<10))&(iv>0); FO=np.sum((fl[ko]-np.median(fl[kc]))*np.gradient(w)[ko])
        dv=20/C; Ib=b.sum()*dv; In=na.sum()*dv; FHa=(c[0]*Ib+c[1]*In)*L0*(1+Z); FHb=(cb[0]*Ib+cb[1]*In)*4862.68*(1+Z); eb=sb[0]*Ib*4862.68*(1+Z); en=sb[1]*In*4862.68*(1+Z); Fb=cb[0]*Ib*4862.68*(1+Z); Fn=cb[1]*In*4862.68*(1+Z)
        print(shape,o,'[NII]/Ha_narrow %.3f+-%.3f'%(c[2]/c[1],s[2]/c[1]),'F(Ha) %.0f of it narrow %.0f'%(FHa,c[1]*In*L0*(1+Z)),'Hb broad %.0f+-%.0f narrow %.0f+-%.0f'%(Fb,eb,Fn,en),'broad ratio %.1f (2s lower limit %.1f)'%(c[0]*Ib*L0*(1+Z)/Fb,c[0]*Ib*L0*(1+Z)/(max(Fb,0)+2*eb)),'narrow ratio %.1f+-%.1f'%(c[1]*In*L0*(1+Z)/Fn,c[1]*In*L0*(1+Z)/Fn*en/Fn),'[OIII]5008 %.0f'%FO,'([OIII]+Hb)/Ha %.2f'%((1.34*FO+FHb)/FHa),'cont at Ha %.2f, Hb %.2f'%(c[3],cb[2]))
