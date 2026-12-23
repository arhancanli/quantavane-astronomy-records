import numpy as np,csv,math,json
O=json.load(open('data/diff.json')); f=lambda s:float(s) if s not in('','null') else np.nan; PX=1.375
R=list(csv.DictReader(open('data/near2am.csv'))); G=[((f(r['ra'])-197.1699196)*math.cos(math.radians(60.49585))*3600,(f(r['dec'])+60.4958503)*3600,f(r['phot_g_mean_mag']),f(r['phot_rp_mean_mag']),r['source_id']) for r in R]
rng=np.random.default_rng(1); cand=[g for g in G if 15<np.hypot(g[0],g[1])<118 and 14.3<g[2]<16.6]; ch=[cand[i] for i in rng.permutation(len(cand))[:20]]
Z={b:np.load(f'data/diff{b}.npz') for b in (1,2)}; t=Z[2]['t']; q=(t>2014)&(t<2018.95); h=np.where(t>2019.3)[0][:4]
c1,c2=np.array(O['ctrl1']),np.array(O['ctrl2'])
mira=(-15.6,45.4); D2=np.nanmean(Z[2]['D'][h],0); k=np.unravel_index(np.nanargmax(abs(D2)),D2.shape); mx=(-(k[1]-120)*PX,(k[0]-120)*PX); print('strongest change in the field at dE %.1f dN %.1f'%mx,'value',round(float(D2[k]),1))
for i,g in enumerate(ch):
    s1=np.median(c1[i][h])-np.median(c1[i][q]); s2=np.median(c2[i][h])-np.median(c2[i][q])
    if abs(s2)>2 or abs(s1)>2: print('control at %+.0f %+.0f G%.1f steps W1 %.1f W2 %.1f, distance to the strongest variable %.0f"'%(*g[:3],s1,s2,np.hypot(g[0]-mx[0],g[1]-mx[1])))
print('series of strongest variable W2',np.round(Z[2]['D'][:,k[0],k[1]]).tolist())
# how much of that star's change can leak to the target: mean of the difference on a ring of the same distance from it, away from the target
d=np.hypot(*mx); ang0=math.atan2(-mx[0],-mx[1]); v=[]
for a in np.linspace(0,2*np.pi,73)[:-1]:
    x,y=mx[0]+d*math.sin(a),mx[1]+d*math.cos(a)
    if np.hypot(x,y)<14 or max(abs(x),abs(y))>115: continue
    px,py=int(round(120-x/PX)),int(round(120+y/PX)); v.append(np.nanmean(D2[py-1:py+2,px-1:px+2]))
print('leak ring at',round(d),'": median %.1f, 16-84%% %.1f %.1f, n %d'%(np.median(v),*np.percentile(v,[16,84]),len(v)))
# magnitudes: convert peaks to Vega mags with AllWISE stars from Vizier? use unWISE-free way: field zero point from known W1/W2 of isolated catWISE stars
import sys,urllib.parse; sys.path.insert(0,'..'); from vet2 import get
r=get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':'II/328/allwise','-c':'197.16992 -60.49585','-c.rm':1.9,'-out':'RAJ2000,DEJ2000,W1mag,W2mag,e_W1mag,e_W2mag,ccf','-out.max':400})); L=[x.split('\t') for x in r.splitlines() if x and x[0]!='#'][3:]; A=[]
for x in L:
    try: A.append(((float(x[0])-197.1699196)*math.cos(math.radians(60.49585))*3600,(float(x[1])+60.4958503)*3600,float(x[2]),float(x[3]),x[6]))
    except ValueError: pass
print(len(A),'AllWISE stars'); ZP={}
for b in (1,2):
    ref=Z[b]['ref']; z=[]
    for a in A:
        if not 8.5<a[1+b]<12.5 or np.hypot(a[0],a[1])<12 or max(abs(a[0]),abs(a[1]))>112 or any(c is not a and np.hypot(c[0]-a[0],c[1]-a[1])<13 and c[1+b]<a[1+b]+2 for c in A): continue
        px,py=120-a[0]/PX,120+a[1]/PX; yy,xx=np.mgrid[:241,:241]; m=np.hypot(xx-px,yy-py)*PX; s=(m<7); g=np.exp(-(m[s]/(6.4/2.355))**2/2); p=np.linalg.lstsq(np.c_[g,np.ones(s.sum())],ref[s],rcond=None)[0][0]
        if p>0: z.append(a[1+b]+2.5*np.log10(p))
    ZP[b]=float(np.median(z)); print(f'W{b} zero point for a peak of 1: {ZP[b]:.3f}, scatter {1.48*np.median(abs(np.array(z)-ZP[b])):.3f}, n {len(z)}')
json.dump(ZP,open('data/zp.json','w'))
