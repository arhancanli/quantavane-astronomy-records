"""blind second program (frozen code of recheck2: hb3, rule, seen) on the light curves in second/lc; own process"""
from hbx import *; import hb3 as hb,rule; from bg import orb; bf=F2+'second/blind.csv'
key=json.load(open(F2+'second/key.json')); BL={r['label']:r for r in csv.DictReader(open(bf))}
# second program
s0=open(H0+'recheck/finalize.py').read(); R=F2+'second'; hbT0=hb.T0
def seen(l,k,b,d):
    if 'fail' in d: return 0
    o=orb(b); S_=hb.segments(hb.read(f'{R}/lc/{key[l]["id"]}.npz',k)[0]); t=np.concatenate([s[1] for s in S_]); cad=np.concatenate([np.full(len(s[1]),np.median(np.diff(s[1]))) for s in S_]); tpb=hbT0+o['tp']; tm=tpb+np.round((np.median(t)-tpb)/o['P'])*o['P']; x=(t-tm)/(o['P']+d['dP'])-d['off']; c=np.round(x); h=max(.5*d['W'],.02); g=np.abs(x-c)<h; return int(sum(np.sum(cad[g&(c==q)])/o['P']>h for q in np.unique(c)))
OUT=F2+'second/result.jsonl'; dn={json.loads(l)['label'] for l in open(OUT)} if os.path.exists(OUT) else set()
T1=time.time()
while True:
    alive=len(dn)<len(BL) and time.time()-T1<3*3600; n=0
    for l,r in BL.items():
        f=f'{R}/lc/{key[l]["id"]}.npz'
        if l in dn or not os.path.exists(f): continue
        try:
            D=[]
            for kind in 'cs': X,m=hb.read(f,kind); d=hb.analyse(X,orb(r),nper=100,seed=int(l[1:]),full=False); d.update(used=m['used'],nsec=m['nsec']); d.update(passages=seen(l,kind,r,d)); D.append(d)
            v=rule.combine(*D); d=D[v[2]=='s']; open(OUT,'a').write(json.dumps(dict(label=l,verdict=v[0],note=v[1],flux=v[2],**{k:d.get(k) for k in('off','any_off','dw','w_lc_e','amp','z','s2','rho','passages','nexp','nrep','dP')},ecl=d.get('ecl',[]),used=[u[:2] for u in d['used']]),default=float)+'\n'); dn.add(l); n+=1
        except Exception as x: print('ERR second',l,repr(x)[:120],flush=True); dn.add(l)
    print('second program done',len(dn),'of',len(BL),time.ctime(),flush=True)
    if not n and not alive: break
    if not n: time.sleep(20)
print('RESULT second',len(dn),'of',len(BL),time.ctime(),flush=True)
