"""frozen verdict of the third program's program on out/runall.jsonl"""
import json,collections,numpy as np
H='./'
def single(p,we):
    if not p: return 'UNCLEAR',0
    null=max(p['pmax'],p['nmax']); sc=p['D']/max(null,1e-3) if null>0 else 99.; ok=[a>s for _,a,s in p['sec']]
    y=p['D']>=12 and p['D']>=1.5*null and p['D']>=.7*p['Dfree'] and abs(p['dw'])<=max(35,3*we) and p['npas']>=2 and (len(ok)==0 or np.mean(ok)>=.6)
    return ('YES' if y else 'NO' if p['D']<6 or p['D']<p['p95'] else 'UNCLEAR'),min(sc,99.)
def judge(r):
    V=[(single(r.get(k),r['w_e']),k) for k in 'cs' if r.get(k)]
    if not V: return 'UNCLEAR',None,0
    for (v,s),k in sorted(V,key=lambda x:-x[0][1]):
        if v=='YES': return 'YES',k,s
    k=max(V,key=lambda x:r[x[1]]['D'])[1]; v=[x for x in V if x[1]==k][0]; return v[0][0],k,v[0][1]
if __name__=='__main__':
    R=[json.loads(l) for l in open(H+'check/out/runall.jsonl')]; C=collections.defaultdict(collections.Counter)
    import csv; rc={r['id']:r for r in csv.DictReader(open(H+'check/out/recount.csv'))}
    for r in R:
        v=judge(r)[0]; c=rc[r['id']]['cls_ref']; C[(r['k'],c)][v]+=1; C[(r['k'],'all')][v]+=1
    for k in sorted(C): print(k,dict(C[k]))
