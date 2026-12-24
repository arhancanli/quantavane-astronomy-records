import json,csv; from measure import measure
Q={r['source_id']:r for r in csv.DictReader(open('qsoc_highz.csv'))}; B={}
import os
if os.path.exists('xp/main_bp.jsonl'): B={json.loads(l)['source_id']:json.loads(l).get('bp') for l in open('xp/main_bp.jsonl')}
def cls(r):
    line=r['snr']>=5 and r['ew']>=22; b=r['brk']
    if line and b<.45: return 'STEP'
    if line and .45<=b<.55: return 'GREY'
    if line: return 'PASS'
    if r['snr']>=3 and r['ew']>=10 and not b<.55: return 'WEAK'
    return 'NONE'
def clsb(r):
    if r['blue']<.25: return 'FAR'
    if r['blue']>1.30 or r['uv']>1.40 or r['ratio']>1.20: return 'BLUE'
    if .10<=r['ratio']<=1.20 and r['where']=='BP' and r['o3s']>=3 and abs(r['o3off'])<=8: return 'STRONG'
    return 'CAND'
def load():
    T={}
    for l in open('xp/main.jsonl'):
        d=json.loads(l)
        if not d.get('rp'): continue
        s=d['source_id']; d['bp']=B.get(s); r=measure(d); r['A']=cls(r); r['id']=s; r['zq']=float(Q[s]['zq']); r['G']=float(Q[s]['gm']); r['c0']=float(Q[s]['bp_rp'])
        r['B']=clsb(r) if 'blue' in r else ''; T[s]=r
    return T
if __name__=='__main__':
    import collections; T=load(); json.dump(T,open('main_measured.json','w')); print('n',len(T),collections.Counter(r['A'] for r in T.values()),collections.Counter((r['A'],r['B']) for r in T.values() if r['B']))
