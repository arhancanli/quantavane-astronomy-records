# how often does APOGEE count two line systems (Ncomp > 1, S/N > 20) in a star whose velocity stands still? and what do outlier visits look like? one pass over the VizieR visit table
import gzip,math,collections,json
import numpy as np
st=[0,0]; res=collections.Counter(); byt=collections.defaultdict(lambda:[0,0]); out=[]; cur=None; rows=[]
F=lambda x: float(x) if x.strip() not in('','NaN') else math.nan
def close(rows):
    v=[r for r in rows if 0<r[2]<2 and r[1]==r[1] and r[3]>20]
    if len(v)<3: return
    a=np.array([r[1] for r in v]); e=np.sqrt((3.5*np.array([r[2] for r in v])**1.2)**2+.072**2); med=np.median(a); z=(a-med)/e; n=len(v); t=np.array([r[0] for r in v]); 
    if t.max()-t.min()<30: return
    lg=v[0][5]; te=v[0][6]; g='giant' if lg<3.5 else 'Mdwarf' if te<4000 else 'dwarf'
    still=1.4826*np.median(abs(a-med))<.3 and np.sort(abs(z))[int(.6*n)]<2.5
    if still: byt[g][0]+=1; byt[g][1]+=any(r[4]>1 for r in v); res[(g,'visits')]+=n; res[(g,'nc2visits')]+=sum(r[4]>1 for r in v); res[(g,'out5')]+=int((abs(z)>5).sum())
    if n>=5 and still: out.append((g,float(np.sum(((a-(a/e**2).sum()/(1/e**2).sum())/e)**2)/(n-1))))
n=0
for l in gzip.open('../data/rv/ap_vis.tsv.gz','rt'):
    if l[:2]!='2M': continue
    x=l.rstrip('\n').split('\t')
    if len(x)<11: continue
    k=x[0].strip()
    if k!=cur:
        if rows: close(rows)
        rows=[]; cur=k
    try: rows.append((F(x[1]),F(x[2]),F(x[3]),F(x[4]),F(x[5]),F(x[9]),F(x[8])))
    except ValueError: continue
    n+=1
if rows: close(rows)
print('visits read',n); print({k:(v,'%.2f%%'%(100*v[1]/max(v[0],1))) for k,v in byt.items()}); print(dict(res))
for g in('giant','dwarf','Mdwarf'):
    z=np.array([o[1] for o in out if o[0]==g]); print(g,len(z),'reduced chi2 of still stars, percentiles 50 84 95 99:',np.round(np.percentile(z,[50,84,95,99]),2) if len(z) else '')
print('RESULT dbl')
