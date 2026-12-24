"""Second control for Rubin: near-Earth asteroids (Granvik orbits) laid over the same real visits: how many new ones should have been linked, if every visit were searched?"""
import sys; which=sys.argv[1]; sys.argv=['x','1']; exec(open('code/iso_neo.py').read().split("bins=[")[0]); import iso_rubin as R
v=R.load(which); vis=R.Vis(v); end={'all':99999,'to Sep 2025':60949}; tot={}
for lo,hi in [(15,18),(18,20),(20,22),(22,24),(24,26)]:
    m=12000; j=rng.integers(0,n0,m); h=lo+np.log10(1+rng.random(m)*(10**(lgN(hi)-lgN(lo))-1))/(lgN(hi)-lgN(lo)); M0=rng.random(m)*2*np.pi; nn=np.sqrt(c.GM/a[j]**3); pop=10**lgN(hi)-10**lgN(lo); kn=((H>=lo)&(H<hi)&(Y<2026)).sum(); unk=max(0,1-kn/pop)
    O,T,N=R.survey(lambda i,t:xyz(j[i],M0[i]+nn[i]*(t-60000)),h,lambda t:np.arange(m),vis,False,rng,'det')
    for need in (3,4):
        L=R.linked(O,T,N,m,need)
        for kk,ee in end.items(): tot[need,kk,'all']=tot.get((need,kk,'all'),0)+pop/m*np.sum(L<ee); tot[need,kk,'new']=tot.get((need,kk,'new'),0)+unk*pop/m*np.sum(L<ee)
    print('H %d-%d population %.0f unknown %.2f: linked on three nights %.0f, new %.0f (%d simulated)'%(lo,hi,pop,unk,pop/m*np.isfinite(R.linked(O,T,N,m,3)).sum(),unk*pop/m*np.isfinite(R.linked(O,T,N,m,3)).sum(),np.isfinite(R.linked(O,T,N,m,3)).sum()),flush=True)
print({str(k):round(float(x)) for k,x in tot.items()})
