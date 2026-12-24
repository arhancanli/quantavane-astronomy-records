import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from midbh_c2_model import *; import midbh_c2_data as dd
VS=232.99
ACC=dict(A=(-6.9,8.5,8.3,9.8),C=(2.8,-6.0,33.3,12.3),D=(35.7,-19.4,17.7,16.2),E=(7.2,-.9,4.2,7.5),F=(5.2,-1.5,3.8,3.8))   # Haeberle+2024, 1e-3 mas/yr2
def cgrid(x0,x1,y0,y1,s): return np.array([(a,b) for a in np.arange(x0,x1+1e-6,s) for b in np.arange(y0,y1+1e-6,s)])
ring=dd.P1&(dd.r>30); bgd,qf=background(dd.v[ring],ring.sum())
def real(drop=(),los='ACDEF',scale=1.5,x0=0.,y0=0.,prior=1.,cen=None,sel=None,lbg=1.2e-4,own=None,acc=''):
    k=(dd.P1 if sel is None else sel)&(np.hypot(dd.x-x0,dd.y-y0)<10)&(dd.v<300)
    for n in drop: k=k&(dd.o['ID']!=dd.los[n][0])
    I=np.where(k)[0]; ids=dd.o['ID'][I]; L=[]
    for n in los:
        j=np.where(ids==dd.los[n][0])[0]
        if len(j)==0: continue
        vz,ez=dd.los[n][1]-VS,dd.los[n][2]*(scale if n!='F' else 1)
        if n=='E':       # MUSE 261.7+-2.7 and JWST 238.81+-6.76 disagree: weighted mean, error enlarged
            w1,w2=1/2.7**2,1/6.76**2; vz=((261.7-VS)*w1+(238.81-VS)*w2)/(w1+w2); ez=(w1+w2)**-.5*22.89/np.hypot(2.7,6.76)
        L.append((j[0],vz,ez))
    cen=cgrid(-1.,.6,-.6,1.2,.2) if cen is None else cen
    d=Data(dd.x[I]-x0,dd.y[I]-y0,dd.v[I],dd.e[I],cen,prior,bgd,L,lbg,own)
    for n in acc:
        j=np.where(ids==dd.los[n][0])[0]
        if len(j): d.acc[j[0]]=ACC[n]
    return d
W0_=np.r_[1.,np.full(len(EB)-1,.5)]
def scan(d,Ms,As,shape='plummer',cls=((64,21.),),M2=0.,it=70,mono=False,keep=False,qf_=None):
    """returns lnL[cl,M,a] maximised over centre; also centre and weights at each"""
    q_=qf if qf_ is None else qf_; Lg=np.full((len(cls),len(Ms),len(As)),-1e30); info={}
    for ic,(ve,sg) in enumerate(cls):
        cl=Cluster(ve,sg)
        for ia,a in enumerate(As):
            w=W0_
            for im,M in enumerate(Ms):
                T,N=tables(cl,M,a,shape,M2); Q,n,bg=d.comps(cl,smear(T),N,lambda r:cl.phi(r)+dark(r,M,a,shape)+G*M2*(1/1.85-1/np.hypot(r,1.85)),(lambda r:gor(r,M,a,shape)) if d.acc else None)
                
                if mono: Q[...,1:]=np.cumsum(Q[...,1:],-1); n[...,1:]=np.cumsum(n[...,1:],-1)      # f may only fall with binding energy
                L,ww=em(Q,n,bg,q_,w,it); L=L+d.lp; j=L.argmax(); Lg[ic,im,ia]=L[j]; w=np.maximum(ww,3e-3)
                if keep: info[ic,im,ia]=(d.cen[j],ww[j],L)
    return Lg,info
