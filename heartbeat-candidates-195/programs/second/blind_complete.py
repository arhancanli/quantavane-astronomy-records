"""the blind list of the second program was 5 rows shorter than its key (454 of 459). This program (1) makes every row again from the ranked list and compares the 454 old ones,
(2) writes the complete list, (3) runs the unchanged second program on the 5 missing stars and on 3 old ones as a control, (4) joins old and new results"""
import sys,json,csv,time,os; REL=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; H=os.path.dirname(REL.rstrip('/'))+'/'; F2=H+'search/'
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[k]='1'
sys.dont_write_bytecode=True; sys.path[:0]=[H+'code',F2+'second',F2+'code',H+'common']
import numpy as np, hb3 as hb, rule; from bg import orb
src=open(F2+'code/hbfull2_second.py').read(); a=src.index("def seen("); b=src.index("OUT=F2")
key=json.load(open(F2+'second/key.json')); OLD={r['label']:r for r in csv.DictReader(open(F2+'second/blind.csv'))}; Q={r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))}; cols=list(next(iter(OLD.values())))
def row(l,k): q=Q[k['id']]; return dict(label=l,**{c:q[c] for c in('ra','dec','G','teff','P','P_e','e','e_e','tp_e','w_e')},tp_days_after_J2017p5_TCB=float(q['tp'])+k['shift']*float(q['P']),w_deg=q['w'])
NEW={l:row(l,k) for l,k in key.items()}; bad=[(l,c,OLD[l][c],NEW[l][c]) for l in OLD for c in cols if c!='label' and abs(float(OLD[l][c] or 'nan')-float(NEW[l][c] or 'nan'))>1e-6*max(1,abs(float(OLD[l][c] or 0)))]
print('key',len(key),'old rows',len(OLD),'missing',[l for l in key if l not in OLD],'differences in old rows',len(bad),bad[:3])
with open(REL+'out/blind_all.csv','w') as f: w=csv.DictWriter(f,cols); w.writeheader(); w.writerows([OLD.get(l) or {c:NEW[l][c] for c in cols} for l in key])
R=F2+'second'; hbT0=hb.T0; exec(src[a:b]); ORES={(r:=json.loads(l))['label']:r for l in open(F2+'second/result.jsonl')}; miss=[l for l in key if l not in ORES]; ctl=['N001','N003','N006']; add=[]
for l in ctl+miss:
    r={k:str(v) for k,v in NEW[l].items()} if l in miss else OLD[l]; f=f'{R}/lc/{key[l]["id"]}.npz'; D=[]; t0=time.time()
    for kind in 'cs': X,m=hb.read(f,kind); d=hb.analyse(X,orb(r),nper=100,seed=int(l[1:]),full=False); d.update(used=m['used'],nsec=m['nsec']); d.update(passages=seen(l,kind,r,d)); D.append(d)
    v=rule.combine(*D); d=D[v[2]=='s']; rec=dict(label=l,verdict=v[0],note=v[1],flux=v[2],**{k:d.get(k) for k in('off','any_off','dw','w_lc_e','amp','z','s2','rho','passages','nexp','nrep','dP')},ecl=d.get('ecl',[]),used=[u[:2] for u in d['used']])
    if l in ctl: print('control',l,v[0],'as before',ORES[l]['verdict']==v[0],'amp',d.get('amp'),ORES[l]['amp'],flush=True)
    else: add.append(rec); print(l,key[l],v[:2],round(time.time()-t0),'s',flush=True)
with open(REL+'out/second_all.jsonl','w') as f:
    for l in key: f.write(json.dumps(ORES.get(l) or next(x for x in add if x['label']==l),default=float)+'\n')
n=sum(1 for _ in open(REL+'out/second_all.jsonl')); print('RESULT blind list complete',n,'of',len(key),time.ctime())
