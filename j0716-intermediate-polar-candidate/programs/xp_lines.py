"""Line indices of all spectra, the place of the star among white dwarfs and accretors, and the test CV against DQ on the whole shape (400 to 800 nm).
usage: python xp_lines.py      reads data/xp_spectra.csv and data/xp_stars.csv, writes tables/xp_indices.csv and results/xp_lines.json"""
import os,csv,json,numpy as np
from xp_index import W,index,PLACES,STAR
H=os.path.dirname(os.path.abspath(__file__)); P=lambda *a: os.path.join(H,'..',*a)
S={r['source_id']:r for r in csv.DictReader(open(P('data','xp_stars.csv')))}; F={r['source_id']:np.array([float(r['f%d'%x]) for x in W]) for r in csv.DictReader(open(P('data','xp_spectra.csv')))}; assert set(S)==set(F),'stars and spectra differ'
WD=('DQ','DA','DC','DB'); AC=('IP','polar','DN','CV','unfitted DQ'); I={i:{n:index(f,*p) for n,p in PLACES.items()} for i,f in F.items()}; cls=lambda c: [i for i in S if S[i]['class'] in c]; wd,ac=cls(WD),cls(AC); Z={i:{} for i in S}; out={'white dwarfs':len(wd),'accretors':len(ac),'count':{c:len(cls((c,))) for c in WD+AC}}
for n in PLACES:
    v=np.array([I[i][n] for i in wd]); m=np.median(v); s=1.4826*np.median(abs(v-m)); [Z[i].__setitem__(n,(I[i][n]-m)/s) for i in S]; out[n]=dict(median_wd=m,scatter_wd=s,star=I[STAR][n],z_star=Z[STAR][n],wd_above_star=int(sum(I[i][n]>=I[STAR][n] for i in wd)),largest_z_wd=float(max(Z[i][n] for i in wd)),median_z={c:float(np.median([Z[i][n] for i in cls((c,))])) for c in WD+AC},share_z5={c:float(np.mean([Z[i][n]>=5 for i in cls((c,))])) for c in WD+AC},share_z3={c:float(np.mean([Z[i][n]>=3 for i in cls((c,))])) for c in WD+AC})
# shape: logarithm of the flux in steps of 10 nm, quadratic curve removed; linear discriminant with a ridge, each star left out in turn
E=np.arange(400,801,10); xm=(E[1:]+E[:-1])/2
def shape(f): v=np.array([np.log10(max(f[(W>=a)&(W<b)].mean(),1e-3*np.median(f))) for a,b in zip(E[:-1],E[1:])]); return v-np.polyval(np.polyfit((xm-600)/200,v,2),(xm-600)/200)
def lda(A,B,x): ma,mb=A.mean(0),B.mean(0); C=(np.cov(A.T)*(len(A)-1)+np.cov(B.T)*(len(B)-1))/(len(A)+len(B)-2); C+=np.eye(len(C))*np.trace(C)/len(C)*.3; w=np.linalg.solve(C,ma-mb); return float(w@(x-(ma+mb)/2))
X={i:shape(f) for i,f in F.items()}; dq=cls(('DQ',)); sc={}
for i in ac+dq+[STAR]: sc[i]=lda(np.array([X[j] for j in ac if j!=i]),np.array([X[j] for j in dq if j!=i]),X[i])
out['shape']=dict(star=sc[STAR],accretors_right=float(np.mean([sc[i]>0 for i in ac])),dq_right=float(np.mean([sc[i]<0 for i in dq])),dq_above_star=int(sum(sc[i]>=sc[STAR] for i in dq)),accretors_below_star=int(sum(sc[i]<=sc[STAR] for i in ac)),largest_dq=max(sc[i] for i in dq),median_accretor=float(np.median([sc[i] for i in ac])),median_dq=float(np.median([sc[i] for i in dq])))
json.dump(out,open(P('results','xp_lines.json'),'w'),indent=1)
with open(P('tables','xp_indices.csv'),'w') as f:
    f.write('source_id,class,name,index_h_alpha,z_h_alpha,index_h_beta,z_h_beta,z_570,z_720,z_788,shape_cv_minus_dq\n')
    for i in sorted(S,key=lambda i: -Z[i]['H alpha']): f.write(','.join([i,S[i]['class'],S[i]['name'].replace(',',' ')]+['%.4f'%I[i]['H alpha'],'%.1f'%Z[i]['H alpha'],'%.4f'%I[i]['H beta'],'%.1f'%Z[i]['H beta']]+['%.1f'%Z[i][n] for n in PLACES if n.startswith('no')]+['%.2f'%sc[i] if i in sc else ''])+'\n')
print('RESULT xp_lines',len(S),'stars')
