import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refl import *; import time; t0=time.time()
for c in J['chk']:
    P=np.array([c['p']]); DM,rd,th,ok=dist(P); dm=interp(J['Z'])@DM[0]; H=100*np.sqrt(h2(1/(1+np.array(J['Z'])),rnu(1/(1+np.array(J['Z']))),*[P[:,i] for i in(1,)],P[0,2]/100,P[0,3],P[0,4])); print('camb',c['p'],'theta %.6f/%.6f rd %.3f/%.3f max rel DM %.1e H %.1e'%(th[0],c['theta'],rd[0],c['rd'],np.abs(dm/c['DM']-1).max(),np.abs(H/c['H']-1).max()))
D=load('dov'); Q=load('pp'); F=load('ppfix'); E5=load('des5'); U=load('un3'); nd=D['g']==10; nq=Q['g']!=10
print('counts',len(D['z']),nd.sum(),len(Q['z']),nq.sum(),'groups',sorted(set(Q['g'])),{int(k):int((Q['g']==k).sum()) for k in sorted(set(Q['g']))},{int(k):int((D['g']==k).sum()) for k in sorted(set(D['g']))})
one={'pp':mk(Q),'un3':mk(U),'des5':mk(E5),'dov':mk(D),'ppfix':mk(F)}
# direct check of the compression against the uncompressed list
for nm,s in(('dov',one['dov']),):
    x=shape(dist(np.array([[.0224,.141,66.,-.7,-1.]]))[0])[0]; r=sl.solve_triangular(s.L,np.stack([s.y-s.W@x,np.ones(s.n)],1),lower=True); print('direct',r[:,0]@r[:,0]-(r[:,0]@r[:,1])**2/(r[:,1]@r[:,1]),'compressed',-2*s.lnL(x[None])[0])
PUB={'- -':4.7,'desi -':8.0,'- pp':4.9,'- un3':10.1,'- des5':13.6}
B={}
for c in(None,'desi','spa'):
    for k in(None,'pp','un3','des5','dov','ppfix'):
        a=best(c,one.get(k),0); b=best(c,one.get(k),1); d=a[0]-b[0]; h=(b[1][2]/100)**2; B[c,k]=d
        print('%-5s %-6s dchi2 %.2f = %.2f sigma (published %s) LCDM chi2 %.1f | w0 %.3f wa %.2f Om %.4f'%(c,k,d,sig(d),PUB.get('%s %s'%(c or '-',k or '-'),''),a[0],b[1][3],b[1][4],(b[1][1]+.00064)/h),flush=True)
A=Sum(mk(D,nd),mk(Q,nq,Q['g'])); print('primary n',A.n,'zero points',A.ng)
for c in('spa','desi'):
    p1=Post(c,1); p0=Post(c,0); print(c,'nodes',len(p1.lw),'BAO+CMB mean w0 wa',*[np.round(v,3) for v in p1.mean()],'ln B(w0wa:LCDM) BAO+CMB alone %.2f'%(p1.lnZ-p0.lnZ),'edge weight wa<-2.9 %.4f'%p1.w[p1.P[:,4]<-2.9].sum(),'t %.0f'%(time.time()-t0),flush=True)
    a=best(c,A,0); b=best(c,A,1); a0=best(c,None,0); b0=best(c,None,1); S=score(p1,p0,A); da=(a[0]-b[0])/2-(a0[0]-b0[0])/2
    print('  S %.3f | dchi2 of the joint fit %.2f (%.2f sigma), before %.2f | best-fit part %.2f, width part %.2f'%(S,a[0]-b[0],sig(a[0]-b[0]),a0[0]-b0[0],da,S-da),'joint best',np.round(b[1][3:],3),'joint mean',*[np.round(v,3) for v in p1.mean(A.lnL(p1.x))])
    f=lambda q:-2*A.lnL(shape(dist(q[None])[0]))[0]; print('  SN chi2 at the BAO+CMB best fits: constant %.1f changing %.1f (dof %d); smallest possible with free w0 wa Om %.1f'%(f(a0[1]),f(b0[1]),A.n-A.ng,min(best(None,A,1,usebao=False,starts=((.1,-.4),(0,0),(.3,-1.5)))[0],9e9)))
    print('  S with prior flat in H0: %.3f'%score(Post(c,1,flatH=True),Post(c,0,flatH=True),A),'finer grid %.3f'%score(Post(c,1,dw=.0125,da=.05,nq=4),Post(c,0,nq=4),A),flush=True)
print('RESULT r1 done %.0f s'%(time.time()-t0))
