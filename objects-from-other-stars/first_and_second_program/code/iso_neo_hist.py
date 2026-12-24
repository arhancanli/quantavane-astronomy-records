"""Control, second part: known objects are the easy ones. Weight each simulated object by its chance of still being unknown in 2023 (own hazard over the ten years before, scaled so that the unknown share is the real one)."""
import sys; sys.argv=['x','1']; src=open('code/iso_neo.py').read().split("bins=[")[0]; exec(src)
from scipy.optimize import brentq
for lo,hi in [(19,20),(20,21),(21,22),(22,23)]:
    m=5000; j=rng.integers(0,n0,m); h=lo+np.log10(1+rng.random(m)*(10**(lgN(hi)-lgN(lo))-1))/(lgN(hi)-lgN(lo)); M0=rng.random(m)*2*np.pi; nn=np.sqrt(c.GM/a[j]**3); Lp=np.zeros(m);Ly=np.zeros(m); ss=c.EPOCH['2022.0-2026.98'][1]
    for d in range(-3650,366,3):
        t=60000.+d; X=xyz(j,M0+nn*d); ra,de,r,De,ph,el=c.sky(X,np.full(m,t)); V=h+c.light(r,De,ph,False); k=np.nonzero((V<22.5)&(el>55))[0]
        if len(k)==0: continue
        X2=xyz(j[k],(M0+nn*(d+.05))[k]); ra2,de2=c.sky(X2,np.full(len(k),t+.05))[:2]; rt=c.rate(ra[k],de[k],ra2,de2,.05); b=c.glat(ra[k],de[k]); moon=np.full(len(k),(d%29.53)<8)
        l=3*sum(np.log1p(-c.hazard(s,V[k],de[k],el[k],b,rt,moon)) for s in ss)
        if d<0: Lp[k]+=l
        else: Ly[k]+=l
    pop=10**lgN(hi)-10**lgN(lo); kn=((H>=lo)&(H<hi)&(Y<2023)).sum(); unk=1-kn/pop; f=lambda x:np.mean(np.exp(Lp*x))-unk; x=brentq(f,1e-4,50) if f(50)<0 else 50; p=pop*np.mean(np.exp(Lp*x)*(1-np.exp(Ly))); act=((H>=lo)&(H<hi)&(Y>=2023)&(Y<=2025)).sum()/3
    print('%d-%d: unknown share %.2f, history scale %.2f, predicted %.0f, found %.0f per year, ratio %.2f'%(lo,hi,unk,x,p,act,p/act),flush=True)
