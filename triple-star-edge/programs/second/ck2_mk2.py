import sys; sys.path.insert(0,sys.argv[1]); sys.argv=[sys.argv[0],sys.argv[1]]; from ck2_lib import *
T=sample(); k=np.where(pick(T,a_sig=8,strict=1)&(T['Jmin']<40)&(T['ei']<.6))[0]; rng=np.random.default_rng(12)
for tag,n,N,lo,hi in(('C',420,1e4,-.16,.0),('D',110,1e5,-.10,.01)):
    L=[]
    for _ in range(n):
        j=rng.choice(k); eo=rng.uniform(.0,.5); a=rng.uniform(0,360,5); x=rng.uniform(lo,hi); ei,q,qi=T['ei'][j],T['q'][j],T['qin'][j]; R=10**x*MA01(eo,ei,q); L.append('%s_%.4f_%.4f_%.4f_%.3f_%.3f %.4f %.4f %.4f %.4f %.4f 0 %.1f %.1f %.1f %.1f %.1f %g 0'%(tag,10**x,eo,ei,q,qi,qi,q,R,ei,eo,*a,N))
    open(D+'g%s.in'%tag,'w').write('\n'.join(L)+'\n')
