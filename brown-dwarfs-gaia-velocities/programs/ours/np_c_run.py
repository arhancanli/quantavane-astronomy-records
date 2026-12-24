# set C. step "fore": forecast from times, errors, instruments. step "open": the velocities. usage: np_c_run.py fore|open
import sys; sys.path.insert(0,'code'); from np_multi import *
import hashlib,time
X={o['sid']:o for o in json.load(open('data/xapC.json'))}; so=soub(); ST={(s[0],s[1]):s[4] for s in pickle.load(open('data/stations.pkl','rb')) if s[0] in('ESO','RVB','HIR')}; G=json.load(open('data/srcC.json'))
E=collections.defaultdict(list)
for g in('main','supp'):
    for r in csv.DictReader(open(f'data/elC_{g}.csv')):
        if order(r) is not None and r['correlations'] and F(r.get('semi_major_axis',''))>0: E[r['source_id']].append(r)
mass=collections.defaultdict(list)
for r in csv.DictReader(open('data/elC_mass.csv')): mass[r['source_id']].append(r)
def best(s): return max(E[s],key=lambda r:(F(r['significance']) if r['significance'] else 0))
def m1(s):
    q=[z for z in mass[s] if z['m1'] and ('ORBITAL' in z['combination_method'] or 'ASTRO' in z['combination_method'])] or [z for z in mass[s] if z['m1']]; M=F(q[0]['m1']) if q else 1.; g=G.get(s,{}); MG=F(g.get('phot_g_mean_mag'))+5*np.log10(max(F(best(s)['parallax']),1e-3)/100); giant=MG<3.2 and F(g.get('bp_rp'))>.95; return M,(.2 if giant else .1)*M,giant,bool(q)
if sys.argv[1]=='fore':
    out={}
    for s,o in X.items():
        if not E[s]: out[s]=dict(D=None,why='no usable orbit'); continue
        k=gather(o,so,ST)
        if len(k)<3: out[s]=dict(D=None,why='fewer than 3 nights'); continue
        t=np.array([x[0] for x in k]); sg=np.array([x[2] for x in k]); I=[x[3] for x in k]; r=best(s)
        try: D=forecast(r,t,sg,I)
        except Exception as e: out[s]=dict(D=None,why='covariance '+repr(e)[:40]); continue
        ep={i:int(ep15(t[[x==i for x in I]]).max()+1) for i in set(I)}; out[s]=dict(D=float(D),n=len(t),ep=ep,span=float(np.ptp(t)),P=F(r['period']),st=r['solution_type'],known=o['known'],cand=o['cand'])
    json.dump(out,open('data/foreC.json','w')); h=hashlib.sha256(open('data/foreC.json','rb').read()).hexdigest(); print('forecast hash',h,time.strftime('%H:%M:%S')); ok=[(s,x) for s,x in out.items() if x['D']]; print('stars',len(out),'with a forecast',len(ok),'| D>=5',sum(x['D']>=5 for s,x in ok),'of them not known hosts',sum(x['D']>=5 and not x['known'] for s,x in ok),'| 3-5',sum(3<=x['D']<5 for s,x in ok)); print(collections.Counter(x.get('why') for x in out.values() if not x['D']))
    for s,x in sorted(ok,key=lambda z:-z[1]['D']):
        if x['D']>=3 and not x['known']: print(s,'D %.1f'%x['D'],'P %.0f'%x['P'],x['n'],'nights',x['ep'],x['st'][:14],x['cand'][5:],X[s]['m'][0][1])
    print('RESULT fore')
else:
    f=json.load(open('data/foreC.json')); out={}
    for s,x in sorted(f.items(),key=lambda z:-(z[1]['D'] or 0)):
        if not x['D'] or x['D']<3: continue
        k=gather(X[s],so,ST); t=np.array([q[0] for q in k]); V=np.array([q[1] for q in k]); sg=np.array([q[2] for q in k]); I=[q[3] for q in k]; M,Me,giant,hm=m1(s); r=best(s)
        try: z=test(r,t,V,sg,I,M,Me)
        except Exception as e: print(s,'ERR',repr(e)[:80]); continue
        ok=z['gain']>=8 and abs(z['f']-1)<=2*z['sf'] and z['sf']<=.25 and z['p1']>1e-3; out[s]=dict(z,**x,passed=bool(ok),M1=M,giant=giant,G=X[s]['G'],name=X[s]['m'][0][1],rms=float(np.std(PM(r,t,V,sg,I).res(V)))); m=z['m']
        print(s,X[s]['m'][0][1][:18],'KNOWN '+x['known'][:12] if x['known'] else x['cand'][5:],f"D {x['D']:.0f} ep {x['ep']} n {x['n']} | {'PASS' if ok else '----'} gain {z['gain']:.0f} f {z['f']:.2f}+-{z['sf']:.2f} chi2 {z['chi1']:.0f}/{z['dof']} free p {z['pfree']:.0e} rms {out[s]['rms']*1000:.0f} m/s | P {z['P']:.1f}+-{z['sP']:.1f} M {m[2]:.1f} ({m[0]:.1f}-{m[4]:.1f}) M1 {M:.2f} ess {z['ess']:.0f}/{z['essf']:.0f}",flush=True); json.dump(out,open('data/testC.json','w'),default=float)
    print('tested',len(out),'passed',sum(o['passed'] for o in out.values()),'known hosts passed',sum(o['passed'] and bool(o['known']) for o in out.values()),'of',sum(bool(o['known']) for o in out.values())); print('RESULT open')
