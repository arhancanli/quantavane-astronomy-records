import sys; from r_like import *
MEAS=dict(m1=(-.028,.016),m2=(.004,.012))   # replaced below by the numbers of r5b
def rd(files,burn=.4,cut=None):
    O=[]
    for f in files:
        z=np.load(f); H=z['H']; AT=z['AT']; H=H[int(len(H)*burn):]; print(f.split('/')[-1],'steps kept',H.shape[0],'walkers',H.shape[1],'lnL median %.1f max %.1f'%(np.median(H[...,8]),H[...,8].max())); O.append(H.reshape(-1,H.shape[-1]))
    return np.concatenate(O),AT
def names(A,AT): n=len(AT); o=A[:,9:9+5*n].reshape(-1,5,n); return dict(T=A[:,0],b=np.hypot(A[:,1],A[:,2]),V=np.hypot(A[:,3],A[:,4]),lM=A[:,5],rs=A[:,6],L=A[:,8],h=o[:,0],dd=o[:,1]*1e3,m1=o[:,2],m2=o[:,3],vr=o[:,4],top=A[:,9+5*n])
q=lambda x,f='%.2f': '/'.join(f%z for z in np.nanpercentile(x,[2.5,16,50,84,97.5]))
def table(D,s,t):
    print('==',t,'states',s.sum()); 
    if s.sum()<20: return
    print('  T',q(D['T'][s]),'b',q(D['b'][s],'%.0f'),'V',q(D['V'][s],'%.0f'),'logM',q(D['lM'][s],'%.1f'),'rs',q(D['rs'][s],'%.1f'),'reach',q(D['top'][s],'%.1f'))
    for i,a in((1,-33.7),(3,-31.5),(4,-30.)): 
        k=s&(D['top']>a); print('  phi1 %.1f along'%a,q(D['m1'][k,i]),' across',q(D['m2'][k,i]),' dist pc',q(D['dd'][k,i],'%.0f'),' dvr',q(D['vr'][k,i],'%.1f'),' share along<0.05: %.4f  <0: %.4f  across<0.05: %.4f'%((D['m1'][k,i]<.05).mean(),(D['m1'][k,i]<0).mean(),(D['m2'][k,i]<.05).mean()))
if __name__=='__main__':
    A,AT=rd(sys.argv[1:]); D=names(A,AT); ok=np.isfinite(D['m1'][:,1]); table(D,ok,'all that make the picture (published likelihood)'); r=ok&(np.abs(D['vr'][:,1])<1)&(np.abs(D['vr'][:,4])<1)&(D['top']>-30); table(D,r,'and |dVr|<1 at -33.7 and -30 (the comoving set of 2020)')
    r=ok&(np.abs(D['vr'][:,1])<1); table(D,r,'and |dVr|<1 at -33.7 only')
