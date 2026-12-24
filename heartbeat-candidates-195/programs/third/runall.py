"""true orbits of the 399 with the tests for fakes (T), own orbit shifted (H), orbit of another star (X). resumable"""
import sys,json,csv,time,os; H='./'; sys.path.insert(0,H+'check/code'); import refgp as G, numpy as np
Q={r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))}; I=[r['gaia_dr4'] for r in csv.DictReader(open(H+'search/table.csv'))]; I.sort(); seed=int(open(H+'check/out/seed.txt').read().split()[0]); rng=np.random.default_rng(seed); J=[]
for i in I: J.append(('T',i,0.,i))
for i in I: J.append(('H',i,round(float(rng.uniform(.25,.75)),4),i))
for i in I:
    j=i
    while j==i or abs(float(Q[j]['P'])/float(Q[i]['P'])-1)<.06: j=I[int(rng.integers(len(I)))]
    J.append(('X',i,0.,j))
fo=H+'check/out/runall.jsonl'; done={(r['k'],r['id']) for r in map(json.loads,open(fo))} if os.path.exists(fo) else set(); t0=time.time(); g=open(fo,'a'); print('START',len(J),'have',len(done),time.ctime(),flush=True)
for k,i,sh,j in J:
    if (k,i) in done: continue
    q=Q[j]; P=float(q['P']); M=float(q['M1'])+.6*float(q['M1']); a=4.208*(P*P*M)**(1/3.)
    try: o=G.one(f'{H}search/second/lc/{i}.npz',P,float(q['P_e']),float(q['e']),float(q['w']),float(q['w_e']),float(q['tp'])+sh*P,float(q['tp_e']),seed=int(i)%2**31,extra=dict(R1=float(q['R1']),a_rsun=a) if k=='T' else False)
    except Exception as x: o=dict(err=repr(x)[:100]); print('ERR',k,i,o,flush=True)
    o.update(k=k,id=i,shift=sh,orbit=j,PG=P,e=float(q['e']),w=float(q['w']),w_e=float(q['w_e'])); g.write(json.dumps(o)+'\n'); g.flush()
print('RESULT runall',sum(1 for _ in open(fo)),'of',len(J),round(time.time()-t0),'s',time.ctime(),flush=True)
