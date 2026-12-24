"""tuning only on the first paper's blind lists (recheck/lc, recheck2/lc): true and shifted copies; none of the 399"""
import sys,os,json,csv,time; H='./'; sys.path.insert(0,H+'check/code'); import refgp as G
fo=H+'check/out/tune.jsonl'; done={json.loads(l)['label'] for l in open(fo)} if os.path.exists(fo) else set(); t0=time.time(); K={}
L=[(d,r) for d in('recheck','recheck2') for r in csv.DictReader(open(H+d+'/blind.csv'))]
for d in('recheck','recheck2'): K.update({k[0]:k[1:] for k in json.load(open(H+d+'/key_opened_after_result.json'))})
for d,r in L:
    l=r['label']
    if l in done or time.time()-t0>float(sys.argv[1]): continue
    f=H+f'{d}/lc/{l}.npz'
    if not os.path.exists(f): f=H+f'{d}/lc/{K[l][0]}.npz'
    if not os.path.exists(f): continue
    try: o=G.one(f,*[float(r[k]) for k in('P','P_e','e','w_deg','w_e','tp_days_after_J2017p5_TCB','tp_e')],seed=int(l[1:]))
    except Exception as x: print('ERR',l,repr(x)[:120]); continue
    o.update(label=l,key=K[l],P=float(r['P']),e=float(r['e']),w_e=float(r['w_e'])); open(fo,'a').write(json.dumps(o)+'\n')
print('tuned',sum(1 for _ in open(fo)) if os.path.exists(fo) else 0,'of',len(L),round(time.time()-t0),'s')
