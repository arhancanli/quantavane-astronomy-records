"""Scrambled control: every light curve in LIST is tested with the orbit (P,e,w,T0) of ANOTHER star of the list. usage: scramble.py LIST.csv OUT.jsonl N"""
import sys,os,csv,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import hb_test as T, numpy as np
L=[r for r in csv.DictReader(open(sys.argv[1])) if os.path.exists(f"{T.H}/data/lc/{r['source_id']}.npz")][:int(sys.argv[3])]; done={json.loads(l)['id'] for l in open(sys.argv[2])} if os.path.exists(sys.argv[2]) else set()
rng=np.random.default_rng(11); 
with open(sys.argv[2],'a') as g:
    for i,v in enumerate(L):
        j=i
        while j==i or abs(float(L[j]['P'])/float(v['P'])-1)<.05: j=int(rng.integers(len(L)))
        u=dict(v); u.update({k:L[j][k] for k in('P','P_e','e','e_e','tp','tp_e','w','w_e')}); u['known']='SCRAMBLED'
        if v['source_id'] in done: continue
        try: g.write(json.dumps(T.one(u))+'\n'); g.flush()
        except Exception as x: print('ERR',repr(x)[:80])
print('RESULT scrambled',len(L))
