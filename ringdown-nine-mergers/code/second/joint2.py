# joint value of program B from the tail-filled samples; the two odd events by detector and waveform; near misses of the selection added
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from score import *
from scipy.ndimage import gaussian_filter
fe=np.r_[F-.0025,F[-1]+.0025]; xe=np.r_[X-.005,X[-1]+.005]
def LT(s,w,h=.7):
    q=lambda x,p: np.interp(p,np.cumsum(w[np.argsort(x)])/w.sum(),np.sort(x)); ne=min(w.sum()**2/(w**2).sum(),4000); bw=[h*min((q(s[:,k],.84)-q(s[:,k],.16))/2,c)*ne**(-1/6) for k,c in ((0,.15),(1,.4))]; g=np.histogram2d(s[:,0],s[:,1],bins=[fe,xe],weights=w)[0]; g=gaussian_filter(g,[max(1,bw[0]/.005),max(1,bw[1]/.01)],mode='reflect',truncate=6); return np.log(g/g.max()+1e-9)
f=lambda v:'%+.3f [%+.3f, %+.3f]'%(v[1],v[0],v[2])
if __name__=="__main__":
    G={}
    for n in N9:
        z=np.load(f'{D}/tail_{n}.npz'); G[n]=[LT(z['s'].astype(float),z['w'],h) for h in (.5,.7,1.)]
    for i,h in enumerate((.5,.7,1.)): J=sum(G[n][i] for n in N9); m=np.exp(J-J.max()).sum(0); print('B joint, filled tails, smoothing',h,f(st(J)),'peak %+.2f'%X[m.argmax()],'relative height at -0.1,0,0.1,0.2,0.3:',[round(float(np.interp(v,X,m/m.max())),2) for v in (-.1,0,.1,.2,.3)])
    print('leave one out',{n[2:]:round(float(st(sum(G[m][1] for m in N9 if m!=n))[1]),3) for n in N9}); print('without both odd events',f(st(sum(G[m][1] for m in N9 if m not in (N9[0],N9[3])))))
    r=np.random.default_rng(1); print('five loudest',f(st(sum(G[n][1] for n in N9[:5]))))
    for n in (N9[0],N9[3]):
        for t in ('H1','L1','E'):
            fn=f'{D}/diag/{n}_{t}.npz'
            if os.path.exists(fn): z=np.load(fn); B=z['B']; k=B.shape[1]-2; print(n,t,'B dtau',np.quantile(B[:,k],[.05,.5,.95]).round(2),'dfreq',np.quantile(B[:,k-1],[.05,.5,.95]).round(2),'A 10M',st(LA(z)).round(2),'SNR %.1f'%np.sqrt((z['snr']**2).sum()))
        z=np.load(f'{D}/on_{n}.npz'); print(n,'start-time scan, median [5,95]:',[(x,*st(LA(z,i)).round(2)) for i,x in enumerate(XS)][:5])
    nm='GW250827_012757 GW250904_134952 GW250712_142532 GW250204_055259 GW250227_001245'.split(); nm=[n for n in nm if os.path.exists(f'{D}/on_{n}.npz')]; GN={n:grids(f'{D}/on_{n}.npz') for n in nm}; G9={n:grids(f'{D}/on_{n}.npz') for n in N9}
    for n in nm: print('near miss',n,'A',f(st(GN[n][0])),'B',f(st(GN[n][1])))
    if nm: print('nine + near misses: A',f(st(sum(G9[n][0] for n in N9)+sum(GN[n][0] for n in nm))),'B',f(st(sum(G[n][1] for n in N9)+sum(GN[n][1] for n in nm))))
