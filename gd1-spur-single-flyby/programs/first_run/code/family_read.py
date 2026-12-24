import numpy as np,os,sys,glob
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); n='T bx by vx vy lm lr tg L hole p0 p1 d2 ddist m1a m1b m1c m2 vr chi m1mean m1_33 Lpic'.split()
def get(mode,cut=-9.):
    O=[]
    for f in sorted(glob.glob(H+f'/data/family_{mode}_*.npy')):
        C=np.load(f); C=C[len(C)//2:]; print(os.path.basename(f),'steps kept',len(C),'lnp med %.1f max %.1f'%(np.median(C[...,8]),C[...,8].max()),'walkers with picture lnL>%g: %d of %d'%(cut,(np.median(C[...,22],0)>cut).sum(),C.shape[1])); O.append(C.reshape(-1,C.shape[-1]))
    return np.concatenate(O)
def show(A,t):
    if not len(A): print(t,'none'); return
    c={k:A[:,i] for i,k in enumerate(n)}; b=np.hypot(c['bx'],c['by']); v=np.hypot(c['vx'],c['vy']); q=lambda x,f='%.2f': '/'.join(f%z for z in np.percentile(x,[5,50,95])); print(t,'n',len(A),'| T Gyr',q(c['T']),'b pc',q(b,'%.0f'),'V',q(v,'%.0f'),'logM',q(c['lm']),'rs pc',q(10**c['lr'],'%.0f')); print('    d_mu1 at -34.5',q(c['m1a']),' -31.5',q(c['m1b']),' -28.5',q(c['m1c']),' d_mu2',q(c['m2']),' dVr',q(c['vr'],'%.1f'),' ddist pc',q(c['ddist'],'%.0f'),' chi2(5) ',q(c['chi'],'%.1f'))
if __name__=='__main__':
    P=get('picture'); g=P[:,22]>-9; show(P[g],'PICTURE'); 
    for x in(11.1,18.2): print('share of picture family with chi2(5 numbers) < %.1f: %.4f'%(x,(P[g][:,19]<x).mean()))
    print('share with d_mu1(-31.5) > 0.1:',(P[g][:,15]>.1).mean().round(3),' > 0:',(P[g][:,15]>0).mean().round(3),'  < -0.1:',(P[g][:,15]<-.1).mean().round(3))
    try: M=get('motion'); g=M[:,22]>-9; show(M[g],'MOTION'); i=np.argsort(-M[:,8]); u=[]; 
    except ValueError: sys.exit('no motion chain yet')
    for k in i:
        if all(np.abs(M[k][:8]-M[j][:8]).max()>.02 for j in u): u.append(k)
        if len(u)==6: break
    for k in u: print('best: '+' '.join('%s=%.3g'%(n[j],M[k][j]) for j in range(len(n))))
