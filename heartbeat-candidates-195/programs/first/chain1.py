"""one process: (1) file lists, (2) two download threads, (3) scrambled control, (4) blind second program. resumable. logs with START / RESULT"""
from hbx import *; import queue,glob,hashlib,traceback
import fetch,hb3 as hb,rule; from bg import orb
VD=verdicts(); PA=[v for v in VD if v['cls']=='pass']; rng=np.random.default_rng(20261224); fail=[v for v in VD if v['cls']=='none']; B=[fail[i] for i in rng.permutation(len(fail))[:400]]; kept=[v for v in VD if v['cls'] in('pass','loose','pulse')]; A=[kept[i] for i in rng.permutation(len(kept))[:300]]
LC=F2+'data/lc/'
for d in ('results/full/data/lc','data/lc'):
    for f in os.listdir(H0+d):
        if f.endswith('.npz') and not os.path.lexists(LC+f): os.symlink(H0+d+'/'+f,LC+f)
print('START',time.ctime(),'pass',len(PA),'pool a',len(A),'pool b',len(B),flush=True)
pf=F2+'out/products.json'; PD=json.load(open(pf)) if os.path.exists(pf) else {}; xk=[r for r in Q.values() if r['known'] and not os.path.lexists(LC+r['source_id']+'.npz')][:6]
W=[(v['id'],v['tic']) for v in PA+B if v['id'] not in PD]
for i in range(0,len(W),20):
    c=W[i:i+20]
    try: o=files([t for _,t in c])
    except Exception as e: print('files failed',i,repr(e)[:80],flush=True); continue
    for s,t in c: PD[s]=[t,o[t]]
    json.dump(PD,open(pf,'w'))
PD=json.load(open(pf)); T.PR.clear(); T.PR.update({k:v for k,v in PD.items() if v[1]}); print('file lists',len(PD),'empty',sum(not v[1] for v in PD.values()),time.ctime(),flush=True)
# blind list of the second program: PASS stars at the true time, 60 copies with a wrong time
bf=F2+'second/blind.csv'
if not os.path.exists(bf):
    L=[dict(id=v['id'],shift=0.) for v in PA]+[dict(id=PA[i]['id'],shift=round(float(rng.uniform(.2,.8)),3)) for i in rng.permutation(len(PA))[:60]]; o=rng.permutation(len(L)); key={}; w=csv.writer(open(bf,'w')); w.writerow('label,ra,dec,G,teff,P,P_e,e,e_e,tp_days_after_J2017p5_TCB,tp_e,w_deg,w_e'.split(','))
    for n,j in enumerate(o):
        q=Q[L[j]['id']]; l='N%03d'%(n+1); key[l]=L[j]; w.writerow([l,q['ra'],q['dec'],q['G'],q['teff'],q['P'],q['P_e'],q['e'],q['e_e'],float(q['tp'])+L[j]['shift']*float(q['P']),q['tp_e'],q['w'],q['w_e']])
    json.dump(key,open(F2+'second/key.json','w')); print('blind list',len(L),'key sha',hashlib.sha256(open(F2+'second/key.json','rb').read()).hexdigest()[:16],flush=True)
key=json.load(open(F2+'second/key.json')); BL={r['label']:r for r in csv.DictReader(open(bf))}
# downloads
fetch.R=F2+'second'
for f in glob.glob(H0+'recheck/lc/H*.npz')+glob.glob(H0+'recheck2/lc/H*.npz'):
    z=np.load(f)
    for k in z.files:
        if k[0]=='t': a,b=z[k][0],z[k][-1]; q=fetch.TM.get(int(k[1:]),(9e9,0)); fetch.TM[int(k[1:])]=(min(a,q[0]),max(b,q[1]))
class E404(Exception): code=404
def g2(u,d=None,n=6,to=60):
    k=s3key(urllib.parse.unquote(u.split('?uri=')[1])); z=s3(k)
    if z is None: raise E404('404')
    return z
fetch.get=g2; cur=threading.local()
def l2(ra,de,G):
    t,Sx=PD[cur.id]; tic='%016d'%int(t); p4='/'.join(tic[i:i+4] for i in(0,4,8,12)); o={}
    for s in sorted(int(x) for x in Sx):
        a,b=fetch.span(s); o[s]={'TESS-SPOC':(f'mast:HLSP/tess-spoc/s{s:04d}/target/{p4}/hlsp_tess-spoc_tess_phot_{tic}-s{s:04d}_tess_v1_lc.fits',0,a,b),'QLP':(f'mast:HLSP/qlp/s{s:04d}/{p4}/hlsp_qlp_tess_ffi_s{s:04d}-{tic}_tess_v01_llc.fits',0,a,b)}
    return o,tic
fetch.listing2=l2; dq=queue.Queue(); DL=open(F2+'log/download.log','a')
def job(k,i):
    q=Q[i]
    if k=='b': T.load(i,q['ra'],q['dec'],float(q['P']),float(q['tp'])+T.TREF,float(q['P_e'])); return 'b ok' if os.path.lexists(LC+i+'.npz') else 'b none'
    cur.id=i; return fetch.star2(i,float(q['ra']),float(q['dec']),float(q['G']),float(q['P']),float(q['tp']),F2+f'second/lc/{i}.npz')
def work():
    while True:
        try: k,i=dq.get_nowait()
        except queue.Empty: return
        try: a=job(k,i)
        except Exception as e: a='FAIL '+repr(e)[:90]
        if a!='have': print(time.strftime('%H:%M:%S'),k,i,str(a)[:200],NET['n'],round(NET['b']/1e6),'MB',file=DL,flush=True)
[dq.put(('b',v['id'])) for v in B if not os.path.lexists(LC+v['id']+'.npz')]; [dq.put(('p',v['id'])) for r in (0,1) for v in PA]; TH=[threading.Thread(target=work,daemon=True) for _ in range(2)]; [t.start() for t in TH]
# scrambled control: every curve with the orbit of another tested star
OR=[v['id'] for v in VD if v['cls']!='nodata']; fo=F2+'out/scramble.jsonl'; done={json.loads(l)['id'] for l in open(fo)} if os.path.exists(fo) else set()
def scr(pool,nm):
    n=0
    for v in pool:
        i=v['id']; r2=np.random.default_rng(int(i)%2**31+7)
        if i in done or not os.path.exists(LC+i+'.npz'): continue
        j=i
        while j==i or abs(float(Q[j]['P'])/float(Q[i]['P'])-1)<.05: j=OR[int(r2.integers(len(OR)))]
        u=dict(Q[i]); u.update({k:Q[j][k] for k in('P','P_e','e','e_e','tp','tp_e','w','w_e')}); u['known']='SCRAMBLED'
        try: r=T.one(u); r.update(pool=nm,orbit_of=j,w_e=float(u['w_e'])); open(fo,'a').write(json.dumps(r)+'\n'); done.add(i); n+=1
        except Exception as x: print('ERR',i,repr(x)[:80],flush=True)
    print('scrambled',nm,'new',n,'all',len(done),time.ctime(),flush=True)
scr(A,'a'); scr(B,'b')
# second program
s0=open(H0+'recheck/finalize.py').read(); R=fetch.R; hbT0=hb.T0
def seen(l,k,b,d):
    if 'fail' in d: return 0
    o=orb(b); S_=hb.segments(hb.read(f'{R}/lc/{key[l]["id"]}.npz',k)[0]); t=np.concatenate([s[1] for s in S_]); cad=np.concatenate([np.full(len(s[1]),np.median(np.diff(s[1]))) for s in S_]); tpb=hbT0+o['tp']; tm=tpb+np.round((np.median(t)-tpb)/o['P'])*o['P']; x=(t-tm)/(o['P']+d['dP'])-d['off']; c=np.round(x); h=max(.5*d['W'],.02); g=np.abs(x-c)<h; return int(sum(np.sum(cad[g&(c==q)])/o['P']>h for q in np.unique(c)))
OUT=F2+'second/result.jsonl'; dn={json.loads(l)['label'] for l in open(OUT)} if os.path.exists(OUT) else set()
while True:
    alive=any(t.is_alive() for t in TH); n=0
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
scr(B,'b')
print('RESULT chain1 scramble',len(done),'second',sum(1 for _ in open(OUT)),'of',len(BL),'files',NET['n'],'MB',round(NET['b']/1e6),time.ctime(),flush=True)
