"""A second, separately written measurement of the ASAS-SN light curve of TYC 3137-2851-1.
Input: the Sky Patrol V3 files of the star and of four quiet stars of the same field (folder given on the command line: star.csv, quiet_*.csv).
Half-year medians per camera and band; camera offsets and half-year values are solved together by least squares (weights: square root of the number of points, at most 60);
zero = mean before 2017.5; the mean change of the quiet stars is taken off. Used by nothing else in this release."""
import csv,glob,sys,collections as C,numpy as np
def series(f):
    o=[]
    for r in csv.DictReader(l for l in open(f) if not l.startswith('#')):
        try: t,fl,e=float(r['bjd']),float(r['flux']),float(r['flux_err'])
        except ValueError: continue
        if e>0 and fl/e>10 and r['quality']=='0': o.append((t,fl,r['band'],r['camera']))
    return o
def curve(f):
    D=C.defaultdict(list); [D[(b,c)].append((t,fl)) for t,fl,b,c in series(f)]; K=sorted(x for x in D if len(D[x])>=40); bins=C.defaultdict(dict)
    for x in K:
        a=np.array(D[x]); h=np.floor((2000+(a[:,0]-2451544.5)/365.25)*2).astype(int)
        for u in set(h):
            v=a[h==u,1]
            if len(v)>=8: bins[u][x]=(np.log(np.median(v)),len(v))
    U=sorted(bins); n=len(U)+len(K); A=[]; B=[]
    for i,u in enumerate(U):
        for x,(m,w) in bins[u].items(): row=np.zeros(n); row[i]=1; row[len(U)+K.index(x)]=1; s=min(w,60)**.5; A.append(row*s); B.append(m*s)
    A.append(np.r_[np.zeros(len(U)),np.ones(len(K))]); B.append(0); z=np.linalg.lstsq(np.array(A),np.array(B),rcond=None)[0]; return {u:z[i] for i,u in enumerate(U)}
if __name__=='__main__':
    d=sys.argv[1]; f0=lambda c: np.mean([c[u] for u in c if u/2<2017.5]); T=curve(d+'/star.csv'); Q=[curve(f) for f in sorted(glob.glob(d+'/quiet_*.csv'))]; w=csv.writer(sys.stdout,lineterminator='\n'); w.writerow(['year_middle','change_percent','quiet_stars_mean_percent','quiet_stars_scatter_percent'])
    for u in sorted(T):
        q=[(c[u]-f0(c))*100 for c in Q if u in c]; w.writerow(['%.2f'%(u/2+.25),'%.2f'%((T[u]-f0(T))*100-np.mean(q)),'%.2f'%np.mean(q),'%.2f'%np.std(q,ddof=1)])
