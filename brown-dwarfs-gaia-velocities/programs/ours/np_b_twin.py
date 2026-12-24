# width test for red-dwarf hosts: real pairs whose APOGEE template is below 3900 K
import sys,os; H='./'; sys.path.insert(0,H+'check2'); os.chdir(H+'check2'); exec(open(H+'code/np_pairs.py').read())
import gzip; WB=pickle.load(open(D+'widB.pkl','rb')); T3=collections.defaultdict(list)
for a in tsv(D+'rv/k21_table3.tsv',['ID','HJD','RVel1','RVel2','RVel3']):
    if a[2] and a[3] and not a[4]: T3[a[0]].append((F(a[1])+(2400000 if F(a[1])<1e6 else 0),abs(F(a[2])-F(a[3]))))
need=set(T3)|{o['ap'] for o in json.load(open(D+'xapB.json'))}; te=collections.defaultdict(list); wd=collections.defaultdict(list)
for l in gzip.open(D+'rv/ap_vis.tsv.gz','rt'):
    k=l[:18]
    if k in need: a=[x.strip() for x in l.rstrip('\n').split('\t')]; te[k].append((F(a[8]),F(a[9])))
te={k:np.nanmedian(np.array(v),0) for k,v in te.items()}; red={k for k,v in te.items() if v[0]<3900 and v[1]>3.8}; print('red dwarfs in the double-line list with measured separations',len(red&set(T3)),'and full orbits',len(red&set(K)))
want=(red&set(T3))|{o['ap'] for o in json.load(open(D+'xapB.json')) if o['ap'] in red}
for l in gzip.open(D+'rv/ap_wid.tsv.gz','rt'):
    k=l[:18]
    if k in want:
        a=[x.strip() for x in l.rstrip('\n').split('\t')]
        if len(a)>=7: wd[k].append((F(a[1]),F(a[2]),F(a[3]),F(a[5]),F(a[4])))
pairs={}
for s in red&set(T3):
    w=np.array(wd.get(s,[]))
    if not len(w): continue
    P=[]
    if s in K:
        v1,v2=pair(K[s],w[:,0]); P=[(abs(a-b),x[2]**2-x[1]**2,x[4]) for a,b,x in zip(v1,v2,w)]
    else:
        for t,dv in T3[s]:
            j=np.argmin(abs(w[:,0]-t))
            if abs(w[j,0]-t)<.3: P.append((dv,w[j,2]**2-w[j,1]**2,w[j,4]))
    P=[p for p in P if 4<=p[0]<=40 and np.isfinite(p[1])]
    if P: pairs[s]=P
sing=[]
for s in want-set(T3):
    w=np.array(wd.get(s,[])); 
    if len(w)>=3: sing.append(np.nanmedian(w[:,2]**2-w[:,1]**2))
base=np.nanmedian(sing); print('red pairs with visits at 4 to 40 km/s',len(pairs),'visits',sum(map(len,pairs.values())),'| single red dwarfs of set B',len(sing),'extra width squared percentiles',np.nanpercentile(sing,[5,16,50,84,95]).round(0))
for lo,hi in((4,10),(10,16),(16,22),(22,30),(30,40)):
    x=[p for v in pairs.values() for p in v if lo<=p[0]<hi]
    if x: print(f'separation {lo}-{hi}: visits {len(x)}, extra width squared median {np.median([p[1] for p in x])-base:.0f}, two systems found by the pipeline in {100*np.mean([p[2]>1 for p in x]):.0f} percent')
Bf=json.load(open(D+'b_all.json')); out={}
for s,o in Bf.items():
    wid=np.array(WB[o['ap']]); t=np.array(o['jd']); j=[int(np.argmin(abs(wid[:,0]-x))) for x in t]; S=wid[j,2]**2-wid[j,1]**2; q=json.load(open(D+'widthB.json'))[s]; g=groups(t); r=el_=None
    dv=q['dvmax']; out[s]=dict(dv=dv,S=float(np.nanmedian(S)),Smax=float(np.nanmax(S)))
    dvs=np.linspace(0,1,1); res=[]
    for lab,pool in (('red',pairs),):
        n=k=0
        for v in pool.values():
            x=[p[1] for p in v if .6*min(dv,30)<=p[0]<=1.3*min(dv,30)]
            if x: n+=1; k+=int(np.median(x)<=np.nanmax(S))
        res.append((lab,k,n)); out[s][lab]=[k,n]
    print(s,o['ap'],f"Teff {o['teff']:.0f} M1 {o['M1']:.2f} needed separation up to {dv:.0f}, our largest extra width {np.nanmax(S):.0f} (single level {base:.0f}) | red pairs as narrow {res[0][1]}/{res[0][2]}")
json.dump(out,open(D+'b_twin.json','w')); print('RESULT btwin',len(out))
