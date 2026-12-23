"""Look at one star: 5, 7, 9 parameters, best orbit, acceleration along and across the proper motion, both halves, scan-angle model."""
import sys,numpy as np; sys.path.insert(0,'./first_program'); import wdfit as W
def ls(S,k,sig,extra=None):
    A=W.base(S,k); A=A if extra is None else np.column_stack([A,extra]); w=1/sig; x,*_=np.linalg.lstsq(A*w[:,None],S['w']*w,rcond=None); C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None])); r=(S['w']-A@x)*w; return x,np.sqrt(np.diag(C)),(r**2).sum(),r
def scan(S): p=S['psi']; return np.column_stack([f(k*p) for k in(2,3,4) for f in(np.sin,np.cos)])
def look(sid,k=1.05,verbose=True):
    S=W.load(sid); n=len(S['t']); sig=S['e']*k; o={}
    x5,e5,c5,r5=ls(S,5,sig); x7,e7,c7,r7=ls(S,7,sig); x9,e9,c9,_=ls(S,9,sig); _,_,cs,_=ls(S,5,sig,scan(S)); st=W.Star(S,k); r=st.res(st.y); j,d=st.search(r); x=st.orbit(j[0],r); P,e,ph=st.G[j[0]]
    pa=np.arctan2(x5[3],x5[4]); al=lambda v:(v[0]*np.sin(pa)+v[1]*np.cos(pa),v[0]*np.cos(pa)-v[1]*np.sin(pa)); a=al(x7[5:7]); ea=np.mean(e7[5:7])
    print(sid,'G %.2f n %d span %.2f..%.2f yr transit err %.3f mas plx %.3f+-%.3f pm %.2f %.2f'%(S['g'],n,S['t'][0],S['t'][-1],np.median(sig),x5[2],e5[2],x5[3],x5[4]))
    print('  chi2 per dof 5p %.2f | gains: 7p %.1f, 9p %.1f, orbit %.1f (P %.1f d e %.1f a0 %.3f mas i %.0f -> %.2f MJ, chi2/dof %.2f), scan angle %.1f'%(c5/(n-5),c5-c7,c5-c9,d[0],P*365.25,e,W.a0(x),W.incl(x),W.mass(W.a0(x),x5[2],P),(c5-d[0])/(n-12),c5-cs))
    print('  acceleration mas/yr2: ra %.4f+-%.4f dec %.4f+-%.4f ; along pm %.4f+-%.4f across %.4f'%(x7[5],e7[5],x7[6],e7[6],a[0],ea,a[1]),'; if perspective: v_r = %.0f +- %.0f km/s'%tuple(q*4.74047/(-2*np.hypot(x5[3],x5[4])*x5[2]/206264806) for q in(a[0],ea)))
    return S,x5,x7,st,j,d
if __name__=='__main__':
    for s in sys.argv[1:]: look(int(s))
