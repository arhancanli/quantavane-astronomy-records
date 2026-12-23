"""Second program for key A, sharing no code with the first: csv reader, analytic ring area by polar integration, random directions one by one, affine-invariant ensemble sampler. Follows the text of RULE.md only."""
import csv,math,random
import numpy as np
rng=np.random.default_rng(77); Z=[(1.24,1.53,.10),(1.53,1.95,1.5),(1.95,2.03,.10),(2.03,2.27,.50)]
def fl(x):
    try: return float(x)
    except: return float('nan')
P=[]; skip={'kepler-16','kepler-34','kepler-35','kepler-38','kepler-47','kepler-64','kepler-413','kepler-453','kepler-1647','kepler-1657','kepler-1661','toi-1338','bebop-2','bebop-1'}
for r in csv.DictReader(open('data/catalogue_rows.csv')):
    if r['planet_status']!='Confirmed' or 'Transit' not in r['detection_type']: continue
    p,m,R=fl(r['orbital_period']),fl(r['mass']),fl(r['radius'])
    if not(p>15 and .3<=m<=13 and R>0): continue
    em=max([abs(x) for x in (fl(r['mass_error_min']),fl(r['mass_error_max'])) if x==x] or [9e9])/m; a1,a2=fl(r['radius_error_min']),fl(r['radius_error_max']); eR=(abs(a1)+abs(a2))/2/R
    Ms,Rs,Te,a,e,b,age=(fl(r[k]) for k in ('star_mass','star_radius','star_teff','semi_major_axis','eccentricity','impact_parameter','star_age'))
    if a!=a: a=(Ms*(p/365.25)**2)**(1/3)
    e=0 if e!=e else min(max(e,0),.95); F=Rs**2*(Te/5772.)**4/a**2/math.sqrt(1-e*e)
    if not(em<.5 and eR<.12 and F<147) or age<.2 or b+.10276*R/Rs>1 or any(r['name'].lower().startswith(s+' ') for s in skip): continue
    P.append((r['name'],m,R,max(eR,.02),F))
print('planets',len(P)); M=np.array([p[1] for p in P]); y=np.log([p[2] for p in P]); s=np.array([p[3] for p in P]); FF=np.array([p[4] for p in P])
th=(np.arange(720)+.5)/720*2*np.pi
def size(q):
    A=1.
    for r0,r1,t in Z:
        g=(np.arange(40)+.5)/40*(r1-r0)+r0; vis=(g[:,None]**2*(np.cos(th)**2+q*q*np.sin(th)**2)>1).mean(1); A+=2*q*(1-math.exp(-t/q))*np.sum(g*vis)*(r1-r0)/40
    return .5*math.log(A)
D=[]
while len(D)<1500:
    v=rng.normal(size=3); v/=np.linalg.norm(v)
    if math.degrees(math.acos(abs(v[1])))>=20: D.append(size(max(abs(v[2]),.002)))
D=np.array(D); print('mean ln size gain %.3f, share of directions with over 20 percent: %.2f'%(D.mean(),(D>math.log(1.2)).mean()))
lm=np.log10(M); lF=np.log10(FF/10); X=np.c_[np.ones(len(M)),lm,lm**2,lF]
def logp(q):
    f,ls=q[0],q[1]
    if f<0 or f>1 or ls<math.log(.01) or ls>math.log(.4): return -np.inf
    S=np.sqrt(math.exp(2*ls)+s*s); r=(y-X@q[2:]); g0=np.exp(-.5*(r/S)**2)/S; g1=(np.exp(-.5*((r[:,None]-D[::5])/S[:,None])**2)).mean(1)/S; return np.log((1-f)*g0+f*g1+1e-300).sum()
c0=np.linalg.lstsq(X,y,rcond=None)[0]; nw=32; w=np.array([np.r_[rng.uniform(0,.2),np.log(.1)+.1*rng.normal(),c0+.02*rng.normal(size=4)] for _ in range(nw)]); l=np.array([logp(q) for q in w]); O=[]
for it in range(5000):
    for k in range(nw):
        j=rng.integers(nw-1); j+=j>=k; z=(rng.random()*(2**.5-.5**.5)+.5**.5)**2; q=w[j]+z*(w[k]-w[j]); lq=logp(q)
        if math.log(rng.random())<5*math.log(z)+lq-l[k]: w[k],l[k]=q,lq
    if it>=1000 and it%4==0: O.append(w[:,0].copy())
f=np.concatenate(O); print('SECOND PROGRAM key A: median %.3f, 95%% upper limit %.3f, halves %.3f %.3f'%(np.median(f),np.percentile(f,95),np.percentile(f[:len(f)//2],95),np.percentile(f[len(f)//2:],95)))
