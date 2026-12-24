"""second program, step 2: the same cleaned visits as second.py, plus ONE piece of geometry worked out here by hand: the bright star swings about the pair's centre (half-size from the Gaia velocities, K1 = 32.8 km/s, P 2.324567 d: 1.51 Rsun), and the third star passes at 2 pi 103 Rsun / 77.6 d = 8.3 Rsun a day, so the middle of a dip moves by up to 0.18 d. Template: V shape, 2.9 per cent deep, zero at +-0.27 d (read off the two TESS dips)."""
import os,numpy as np; O=os.path.expanduser('DATA/'); exec(open(O+'second.py').read().split("T0=(3094")[0])
PI,TI=2.324567,3069.8119; a=32.8*86400*PI/2/np.pi/695700; v=2*np.pi*103/77.613; H=a/v; print('swing %.3f d'%H)
def centres(P,s,T0=None,t0=4103.644,n=60):
    # conjunction clock from the TESS dip at t0; s=+1 pair turns like the outer orbit, -1 against it, 0 no swing
    f=lambda t:-s*H*np.sin(2*np.pi*(t-TI)/PI)   # bright star at -sin behind/ahead (velocity curve: -K1 sin)
    Tc=t0-f(t0) if T0 is None else T0; k=np.arange(-n,12); c=Tc+k*P
    for _ in range(8): c=Tc+k*P+f(c)
    return c
def amp(V,c,w=.27,d=.029):
    i=np.clip(np.searchsorted(c,V[:,0]),1,len(c)-1); u=np.minimum(np.abs(V[:,0]-c[i]),np.abs(V[:,0]-c[i-1])); M=-d*np.clip(1-u/w,0,1); W=1/V[:,2]**2; o=M==0; y=V[:,1]-(V[o,1]*W[o]).sum()/W[o].sum()
    if (M<-.003).sum()<2: return 0,9,0
    return (y*M*W).sum()/(M*M*W).sum(),1/(M*M*W).sum()**.5,int((M<-.003).sum())
V={f:visits(f+'.csv') for f in ('star','comp0','comp1','comp2','comp3')}
for s in (1,-1,0):
    # each sense must first fit BOTH TESS dips: period from them
    Ps=np.arange(77.55,77.68,.0005); best=min(Ps,key=lambda P:np.abs(centres(P,s)-3094.650).min()); print('sense %+d: period that fits both TESS dips %.4f'%(s,best)); c=centres(best,s)
    for f in V:
        A,e,n=amp(V[f],c); z=np.array([(lambda q:q[0]/q[1])(amp(V[f],centres(best,s,T0=(c[60-0] if False else 0)+centres(best,0)[60]+x))) for x in np.arange(1,76.6,.35)]); W=V[f][(np.abs(V[f][:,0]-3094.6)>2)&(np.abs(V[f][:,0]-4103.6)>2)]; B=amp(W,c)
        print('   %-6s A %.2f+-%.2f (%.1f sigma, %d visits); other phases sd %.2f highest %.1f, as high %d of %d; without the TESS nights %.2f+-%.2f'%(f,A,e,A/e,n,z.std(),z.max(),(z>=A/e).sum(),len(z),B[0],B[1]))
        if s==0 and f=='star': break
W=V['star']; PP=np.arange(76.6,78.6,.002); Z=np.array([(lambda q:q[0]/q[1])(amp(W,centres(p,1))) for p in PP]); i=Z.argmax(); print('ground period with the 2024 dip as anchor: %.3f (%.1f sigma); 77.613 gives %.1f; within 1 sigma: %.3f..%.3f'%(PP[i],Z[i],Z[np.abs(PP-77.613).argmin()],*PP[Z**2>Z[i]**2-1][[0,-1]]))
PP=np.arange(40,160,.004); Z=np.array([(lambda q:q[0]/q[1])(amp(W,centres(p,1,n=int(4300/p)))) for p in PP]); o=np.argsort(Z)[::-1]; out=[]
for i in o:
    if all(abs(PP[i]-x[0])>.1 for x in out): out.append((round(float(PP[i]),3),round(float(Z[i]),1)))
    if len(out)==6: break
print('blind scan 40 to 160 d (anchor 2024 dip):',out)
