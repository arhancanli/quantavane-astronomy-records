import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
T=sample(); k=np.where(pick(T,a_sig=8,strict=1)&(T['Jmin']<40)&(T['ei']<.75))[0]; rng=np.random.default_rng(11)
print('gold for draws',len(k),'median q %.2f qin %.2f ei %.2f eo %.2f'%tuple(np.median(T[c][k]) for c in('q','qin','ei','eo')),file=sys.stderr)
def line(tag,j,fac,N,J=0.,eo=None,ei=None):
    eo=T['eo'][j] if eo is None else eo; ei=T['ei'][j] if ei is None else ei; a=rng.uniform(0,360,5); R=fac*MA01(eo,ei,T['q'][j]); return '%s_%.4f_%.4f_%.4f_%.3f_%.3f %.4f %.4f %.4f %.4f %.4f %.2f %.1f %.1f %.1f %.1f %.1f %g 0'%(tag,fac,eo,ei,T['q'][j],T['qin'][j],T['qin'][j],T['q'][j],R,ei,eo,J,*a,N)
A=[]
for n in range(1500):
    j=rng.choice(k); eo=rng.uniform(.0,.65); A.append(line('A',j,10**rng.uniform(np.log10(.55),np.log10(1.2)),1e4,eo=eo))
open(D+'gA.in','w').write('\n'.join(A)+'\n')
B=[]
for n in range(260):
    j=rng.choice(k); eo=rng.uniform(.0,.65); B.append(line('B',j,10**rng.uniform(np.log10(.72),np.log10(1.02)),1e5,eo=eo))
open(D+'gB.in','w').write('\n'.join(B)+'\n')
