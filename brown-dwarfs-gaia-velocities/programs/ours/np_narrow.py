# added after the width test was seen: model-free count. How many REAL pairs with a mass ratio and separations like the twin needed for each star look as narrow as that star?
import sys; sys.path.insert(0,'code'); src=open('code/np_width.py').read().split("# how often is a REAL pair missed")[0]; import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(src)
W16=json.load(open('data/width16.json')); rng=np.random.default_rng(3)
for lab,sel in (('orbit period under 10 d',lambda s:K[s][0]<10),('10 to 348 d',lambda s:K[s][0]>=10)):
    j=np.array([[q*0+0 if 0 else q,d,S] for s in perstar if sel(s) for q,d,S in zip([perstar[s][0]]*len(perstar[s][1]),perstar[s][1],perstar[s][2])]); k=(j[:,0]>.85)&(j[:,1]>10)&(j[:,1]<20); lh=j[k,0]**3.5; print(lab,'visits',k.sum(),'extra S over single level / theory: median %.2f, 5th percentile %.2f'%tuple(np.percentile((j[k,2]-md)/(5.545*lh/(1+lh)**2*j[k,1]**2),[50,5])) if k.sum()>3 else '')
for s,x in W16.items():
    if x['n']<1: continue
    # dv of the needed twin at the star's own visits is rebuilt from stored maximum; compare mean S of the k widest-separated real visits
    N=0;H=0;st=set();hs=set(); need=x['dvmax']
    for r in perstar:
        q,dv,S,a,_=perstar[r]
        if not .85<=q<=1.01: continue
        k=(dv>=.6*need)&(dv<=1.3*need) if need<25 else (dv>=12)
        if k.any(): st.add(r); N+=k.sum(); h=(S[k]<=x['S']+0).sum(); H+=h; 
        if k.any() and h: hs.add(r)
    print(s,f"median S {x['S']:.0f}; real pairs (q above 0.85, separation 0.6 to 1.3 x {need:.0f} km/s): {len(st)} stars, {N} visits; as narrow: {H} visits in {len(hs)} stars")
w=np.array(W['2M19481450+4010058']); print('KIC 5032950 widths (day, model width, measured width, systems, velocity)'); print(np.round(w[:,[0,1,2,3,5]],2))
