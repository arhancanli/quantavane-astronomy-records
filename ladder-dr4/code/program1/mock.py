"""C5: mock universe. True bright shift 14 uas put in; members then selected by a parallax cut as a clustering code would do. Uses the real errors, clusters and star lists (DR3 errors for selection, half of them for the test release)."""
import sys,numpy as np
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import cluster_zp as cz, json
S=cz.sample(); ast=cz.load('dr3'); cl=json.load(open(cz.D+'clusters_used.json')); rng=np.random.default_rng(5)
for true in (0.,14.):
  for cutn in (99.,3.,2.):
    out=[];same=[]
    for rep in range(3):
        A={};A3={}
        for c,L in S.items():
            plx=1e3*float(cl[c]['Plx']); dep=5*(plx/1e3)**2
            for i,k in L:
                if i not in ast: continue
                a=ast[i]; e3=a[1]; e4=e3/2; r=plx+rng.normal(0,dep)+(true if k=='b' else 0)
                p3=r+rng.normal(0,np.hypot(e3,10)); p4=r+rng.normal(0,np.hypot(e4,8))
                if abs(p3-plx)>cutn*np.hypot(e3,20): continue
                A[i]=(p4,e4)+a[2:5]+(True,0.); A3[i]=(p3,e3)+a[2:5]+(True,0.)
        for AA,o in ((A,out),(A3,same)):
            B=cz.bright(S,AA,cz.cluster_means(S,AA)); o.append(cz.ml(np.array([x[1] for x in B if 6<=x[3]<10.8 and 1<=x[4]<=2.2]),np.array([x[2] for x in B if 6<=x[3]<10.8 and 1<=x[4]<=2.2]))[0])
    print('true %4.0f  member cut %4.0f sigma: found %s mean %.1f (new release), %.1f (release used for the selection)'%(true,cutn,np.round(out,1),np.mean(out),np.mean(same)))
