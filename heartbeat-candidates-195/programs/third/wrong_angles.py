import sys,json,csv,time,numpy as np,collections; H='./'; O=H+'check/'; sys.dont_write_bytecode=True; sys.path[:0]=[O+'code',H+'code']; import refgp as G; from judge import judge,single
Q={r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))}
W=[x for x in json.load(open(O+'out/wrongdir.json')) if abs(x[1])>45]; print('wrong direction, |dw|>45:',len(W),'sin2i>=.25:',sum(x[7]>=.25 for x in W))
c=collections.Counter(); ec=[]
for x in W:
    i=x[0]; q=Q[i]; P=float(q['P']); a=4.208*(P*P*1.6*float(q['M1']))**(1/3.)
    # tide with a FREE angle: put Gaia's angle equal to the light's angle, then ask the same YES; eclipse times keep Gaia's real angle
    wl=(float(q['w'])+x[1])%360
    try: o=G.one(f'{H}search/data/lc/{i}.npz',P,float(q['P_e']),float(q['e']),wl,float(q['w_e']),float(q['tp']),float(q['tp_e']),seed=1,extra=False)
    except Exception as z: print('ERR',i,repr(z)[:80]); continue
    v,k,s=judge(dict(o,w_e=float(q['w_e']))); S=G.read(f'{H}search/data/lc/{i}.npz',k or 'c',P); st=None
    if v=='YES':
        p=o[k]; E=G.Star(S,float(q['e']),float(q['w'])); e=G.extras(E,S,p['P'],p['T'],P,float(q['e']),float(q['w']),1.,[0,1,0],0,None,dict(R1=float(q['R1']),a_rsun=a)); st=e['cut_heat']; C=E.gp
        nu=np.unwrap(E.nu); W_=e['conj']; M=lambda t: np.all([np.abs(((t-p['T'])/p['P']-xx+.5)%1-.5)>h for xx,h in W_],0); E2=G.Star(S,float(q['e']),wl,M); D2=E2.tide(p['P'],p['T']); ok=D2>=9 and D2>.4*p['D']
        c[('sin2i>=.25' if x[7]>=.25 else 'low','stands without conjunctions' if ok else 'rests on eclipse times')]+=1
    else: c[('sin2i>=.25' if x[7]>=.25 else 'low','not confirmed')]+=1
print(dict(c))
import hb_test as T, summary as S1; T.H=H+'search'; S1.Q.update(Q); T.PR.clear(); R=[json.loads(l) for l in open(O+'out/runall.jsonl')]; F=[r for r in R if r['k']!='T' and judge(r)[0]=='YES']; n=0; t0=time.time(); both=[]
for r in F:
    j=r['orbit']; q=dict(Q[r['id']]); q.update({k:Q[j][k] for k in('P','P_e','e','e_e','tp','tp_e','w','w_e')}); q['tp']=float(q['tp'])+r['shift']*float(q['P'])
    if time.time()-t0>95: break
    u=T.one(q); v=S1.verdict(u); n+=1; both.append((r['k'],Q[r['id']]['source_id'][-6:],round(v['z'],1),v['ok'],v['wok'],bool(v['ok'] and v['wok'] and v['z']>2)))
print('my false passes put through the first program:',n,'of',len(F),'pass there too:',sum(b[-1] for b in both),both)
