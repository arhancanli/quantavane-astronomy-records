"""x0 (MA01) when Gaia's own frequency rule |1/P1-1/P2|>0.0015 is also applied to the shuffled sample, for P_in<300 d only (rule cannot act at R>2), with known tilt, and a formula-free count"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import formfit as FF, edgefit as E, fitA as FA
from lib import *
rng=np.random.default_rng(8); g=FA.g; P1,e1,P2,e2=FA.P1,FA.e1,FA.P2,FA.e2
def sh(m,k=40):
    a=np.where(m)[0]; X=[]
    for _ in range(k): j=rng.permutation(a); ok=np.abs(1/P1[a]-1/P2[j])>.0015; ok&=P2[j]/P1[a]>1.3; X.append(np.log10(P2[j]/P1[a]/Rcrit('MA01',e2[j],e1[a],.4,.6))[ok])
    return np.concatenate(X)
x,s=g('x_MA01'),g('s_MA01'); print('violating the frequency rule',(np.abs(1/P1-1/P2)<=.0015).sum())
for nm,m in (('all',P1>0),('P_in<300',P1<300),('P_in<300, e_out error<0.03',(P1<300)&(g('see')<.03)),('P_in 60-300',(P1<300)&(P1>60)),('P_in<60',P1<60),('no backwards star',np.array([r['source_id']!='5631957531114701056' for r in FA.R]))):
    S=sh(m); F,r=FF.go(x[m],s[m],S,(-.15,-.05,.0,.05)); n0=F.noedge(); g_=np.arange(r.x[0]-.1,r.x[0]+.101,.01); pr=[]
    for q in g_: pr.append(min(E.minimize(lambda z:F.nll((q,*z)),r.x[1:],method='Nelder-Mead',options=dict(maxiter=250,xatol=1e-2,fatol=1e-2)).fun,1e9))
    pr=np.array(pr)-min(pr); k=g_[pr<.5]; print('%-28s n %d x0 %.3f [%.3f %.3f] (ratio %.2f) false %.3f gain %.1f | below -0.05: %d vs %.1f, -0.05..0.05: %d vs %.1f'%(nm,m.sum(),r.x[0],k.min(),k.max(),10**r.x[0],1/(1+np.exp(-r.x[3])),n0.fun-r.fun,(x[m]<-.05).sum(),(S<-.05).sum()/40,((x[m]>=-.05)&(x[m]<.05)).sum(),((S>=-.05)&(S<.05)).sum()/40),flush=True)
A=[r for r in rows(L+'data/A.csv')]; V={r['source_id']:r for r in rows(L+'data/val.csv')}; si=[r for r in A if V.get(r['source_id'],{}).get('strict_sample')=='true' and r['gold']=='0' and f(r['Pout'])<3300]; xs=np.array([f(r['x_MA01']) for r in si]); print('strict but not gold (P_out<3300): n',len(xs),'below -0.05:',(xs<-.05).sum(),'-0.05..0.05',((xs>=-.05)&(xs<.05)).sum(),' 0.05..0.3',((xs>=.05)&(xs<.3)).sum())
