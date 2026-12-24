"""The published likelihood (gd1.py lnprob of github abonaca/gd1_spur; 2020 cuts of spur_rv), re-written."""
from r_mod import *; from scipy.interpolate import interp1d
Q=C+'/pub/'   # small files of the public repository abonaca/spur_rv (MIT)
sp=np.load(Q+'spur_track.npz'); poly=np.poly1d(np.load(Q+'polytrack.npy')); fs=interp1d(sp['x'],sp['y'],kind='quadratic',bounds_error=False,fill_value=np.nan)
bins=np.linspace(-60,-20,30); bc=.5*(bins[1:]+bins[:-1]); ED=[-55,-45,-35,-25,-43,-37]; base=((bc>ED[0])&(bc<ED[1]))|((bc>ED[2])&(bc<ED[3])); hat=(bc>ED[4])&(bc<ED[5])
def loop(dE,pc=(3,92)):   # dE of the published code = before - after
    N=len(dE); h=N//2; a=np.where(dE[:h]<np.percentile(dE[:h],pc[0]))[0]; b=np.where(dE[h:]>np.percentile(dE[h:],pc[1]))[0]; m=np.zeros(N,bool); 
    if len(a) and len(b): m[a[0]:b[-1]+h]=True
    return m
def lnp(g,dE,hard=True):
    p1,p2=g[0],g[1]; m=loop(dE); 
    if m.sum()<5 or (~m).sum()<5: return -np.inf,(np.nan,np.nan)
    l=m&(p1>-50)&(p1<-30); 
    if hard and ((p1[l]>-32)&(p2[l]>.8)).sum()<1: return -np.inf,(np.nan,np.nan)
    cs=np.sum((p2[l]-fs(p1[l]))**2/.2**2)/max(l.sum(),1); h=np.histogram(p1[np.abs(p2-poly(p1))<.5],bins)[0]; mb,mh=np.median(h[base]),np.median(h[hat])
    if hard and (mb<5 or mh>.5*mb): return -np.inf,(np.nan,np.nan)
    y=np.where(np.abs(bc+40.5)<4.25,mh,mb); cg=np.sum((h-y)**2/(h+1.))/len(bc); return -(cg+cs),(cg,cs)
def offs(g,dE,at,pc=(1,90)):
    """spur minus stream at the places 'at', as get_delta_vr of the 2020 code (sign turned): dphi2, ddist kpc, dmu1, dmu2, dvr; and the reach of the spur"""
    p1=g[0]; m=loop(dE,pc); 
    if m.sum()<5: return np.full((5,len(at)),np.nan),np.nan
    q=p1[m]; k=np.argmax(q); top=q[k]; s=np.argsort(p1[~m]); o=[]
    for c in g[1:]: x=c[m][:k]; o.append((np.interp(at,q[:k],x) if k>0 else np.full(len(at),np.nan))-np.interp(at,p1[~m][s],c[~m][s]))
    return np.array(o),top
