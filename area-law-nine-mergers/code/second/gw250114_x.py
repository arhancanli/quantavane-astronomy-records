# the LVK's X for GW250114 with 20 different draws of the spin directions before the merger -> gw250114_x.json
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from tied import *
n='GW250114_082203'; z=np.load(f'{FIRST}/on_{n}.npz')['P40']; p=getpre(n); d=[Det(n,i) for i in ('H1','L1')]; o={}; print('START',time.ctime())
for w in (.1,.4):
    r=Ring(d,p['tp']+10.5*p['Mf']*MS,round((lnAf(p)-.4)/DY)*DY,w); L=r.like(kind='amp1')+jac(r); q=np.exp(L-L.max()).sum(-1); q/=q.sum(); Af=np.exp(r.LA); mu=(q*Af).sum(); v=(q*Af*Af).sum()-mu*mu; X=[]
    for s in range(20): rng=np.random.default_rng(s); B=np.exp(areas(z,spinpool(rng),rng)[1]); X.append(float((mu-B.mean())/np.sqrt(v+B.var())))
    o[f'{w}']=dict(X=X,mean=float(np.mean(X)),lowest=min(X),highest=max(X)); print(w,'X mean %.2f, from %.2f to %.2f'%(np.mean(X),min(X),max(X)))
json.dump(o,open(D+'/gw250114_x.json','w'),indent=1); print('RESULT',len(o),time.ctime())
