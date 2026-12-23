"""Random orbits of wide pairs, integrated with orbits.c, and their projection on the sky."""
import ctypes,os,subprocess,numpy as np
from scipy.stats import qmc
import field as fd
H=os.path.dirname(os.path.abspath(__file__));so=os.path.join(H,'liborb.so')
if not os.path.exists(so) or os.path.getmtime(so)<os.path.getmtime(os.path.join(H,'orbits.c')):
    subprocess.check_call(['cc','-O3','-march=native','-shared','-fPIC','-o',so,os.path.join(H,'orbits.c'),'-lm'])
L=ctypes.CDLL(so);D=np.ctypeslib.ndpointer(np.float64,flags='C');I=np.ctypeslib.ndpointer(np.int32,flags='C');J=np.ctypeslib.ndpointer(np.int64,flags='C');ci,cd,cl=ctypes.c_int,ctypes.c_double,ctypes.c_long
L.phi_acc.argtypes=[D,ci,I,ci,cd,cd,cl,D,D,D];L.run.argtypes=[D,ci,I,ci,cd,cd,cl,D,D,J,ci,cd,cd,ci,D,D,D]
class Pot:
    def __init__(s,ls=(),F=None): s.l=np.array(ls,np.int32) if len(ls) else np.zeros(1,np.int32);s.nl=len(ls);s.c=fd.spline(F) if len(ls) else np.zeros((1,1,4));s.a=(len(fd.LR),fd.LR[0],fd.LR[1]-fd.LR[0])
    def __call__(s,X): X=np.ascontiguousarray(X);p=np.empty(len(X));A=np.empty_like(X);L.phi_acc(s.c,s.nl,s.l,*s.a,len(X),X,p,A);return p,A
def start(n,seed,alpha=1.,a0=.07,a1=14.,emax=.985):
    """scrambled Sobol points: ln a uniform (weight a^-0.6 returned), f(e) ~ e^alpha, random phase and orientation"""
    q=qmc.Sobol(6,seed=seed).random(n);a=a0*(a1/a0)**q[:,0];e=np.minimum(q[:,1]**(1/(1+alpha)),emax);M=2*np.pi*q[:,2];E=M+e*np.sin(M)
    for _ in range(80): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))*.9
    c,O,w=2*q[:,3]-1,2*np.pi*q[:,4],2*np.pi*q[:,5];s=np.sqrt(1-c*c)
    p=np.stack([np.cos(O)*np.cos(w)-np.sin(O)*np.sin(w)*c,np.sin(O)*np.cos(w)+np.cos(O)*np.sin(w)*c,np.sin(w)*s],1)
    t=np.stack([-np.cos(O)*np.sin(w)-np.sin(O)*np.cos(w)*c,-np.sin(O)*np.sin(w)+np.cos(O)*np.cos(w)*c,np.cos(w)*s],1)
    k=1/(a**.5*(1-e*np.cos(E)));b=np.sqrt(1-e*e)
    return (a*(np.cos(E)-e))[:,None]*p+(a*b*np.sin(E))[:,None]*t,(-np.sin(E)*k)[:,None]*p+(b*np.cos(E)*k)[:,None]*t,a,e
def evolve(pot,X,V,norb=200,nstep=60,keep=24,four=0,om=0.,seed=0,burn=.4,cap=.5):
    p,_=pot(X);E=.5*(V*V).sum(1)+p;bad=E>-1e-3;q=1/np.sqrt(np.maximum(-2*E,2e-3))      # one orbit = 2 pi q in s; the step is at most 2 pi cap/nstep
    h=2*np.pi/nstep*np.minimum(q,cap);N=np.ceil(norb*nstep*np.maximum(q/cap,1)).astype(np.int64);m0=(burn*N).astype(np.int64);r=np.random.default_rng(seed)
    mk=np.sort(burn+(np.arange(keep)+r.random(keep))/keep*(1-burn)*.9999);o=np.empty((keep,len(X),7));f=np.empty((len(X),4))
    L.run(pot.c,pot.nl,pot.l,*pot.a,len(X),np.ascontiguousarray(np.concatenate([X,V],1)),h,N,four,om,burn,keep,mk,o,f)
    o[:,:,6]*=(N-m0)/f[:,2];o[:,bad,6]=0;return o,f,bad                                         # weights: mean over the window = 1 for every orbit
def boost(pot,X,V): p,A=pot(X);return V*np.sqrt(np.maximum(-(A*X).sum(1)*np.sqrt((X*X).sum(1)),.5))[:,None]
