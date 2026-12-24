# step four: one uniform test for every star of the table, both sets. usage: np_full.py samp|two|swap|twin|gaia
import sys,os; H='./'; os.chdir(H); sys.path.insert(0,'code'); from np_samp import *
import math
def loadall():
    vis=collections.defaultdict(list); el={}; B={}
    for S in('','B'):
        seen=set(vis)
        for a,b in zip(csv.DictReader(open(f'data/visits{S}_blind.csv')),csv.DictReader(open(f'data/visits{S}_rv.csv'))):
            assert a['ap']==b['ap'] and a['jd']==b['jd']
            if a['ap'] not in seen: a['rv']=b['rv']; vis[a['ap']].append(a)
    for p in('el','elB'):
        for g in('main','supp'):
            for r in csv.DictReader(open(f'data/{p}_{g}.csv')): el.setdefault((r['source_id'],r['solution_type']),r)
    for S in 'AB':
        by=collections.defaultdict(list)
        for t in json.load(open(f'data/test_{S}.json')): by[t['sid']].append(dict(t,S=S))
        for k,v in by.items(): B[k]=max(v,key=lambda t:t['sig'])
    return vis,el,B
RC={r['gaia_dr4']:r for r in csv.DictReader(open('check3/reclass_265.csv'))}
def group(s): g=RC[s]['group']; return 'BD list' if 'BDASOI' in g else 'planet list' if 'Gaia-ASOI' in g else 'no list' if g.startswith('rest') else 'none'
CAND=[s for s,r in RC.items() if group(s) in('BD list','planet list','no list') and (r['paper_verdict']=='passes' or s=='2543099755719621120') and (group(s)!='no list' or float(r['dark_mass_mid'])<92)]
mann=lambda K: 10**np.polyval([-2.13e-4,1.42e-4,7.87e-3,-8.43e-4,-0.208,-0.642],K-7.5)
def save(n,o): json.dump(o,open(f'data/full_{n}.json.tmp','w'),default=float); os.replace(f'data/full_{n}.json.tmp',f'data/full_{n}.json')
def get(n): return json.load(open(f'data/full_{n}.json')) if os.path.exists(f'data/full_{n}.json') else {}
step=sys.argv[1]; vis,el,B=loadall()
if step=='samp':
    sys.path.insert(0,'PATH_TO_TAP_HELPER'); from tapr import q; import io
    if not os.path.exists('data/full_ks.csv'):
        r=q("select g.source_id,g.phot_g_mean_mag as g,t.ks_m from gaiadr3.gaia_source as g join gaiadr3.tmass_psc_xsc_best_neighbour as b using (source_id) join gaiadr1.tmass_original_valid as t on t.designation=b.original_ext_source_id where g.source_id in ("+','.join(CAND)+")",500,6,110); assert r[:3]!='ERR',r[:200]; open('data/full_ks.csv','w').write(r)
    KS={r['source_id']:F(r['ks_m']) for r in csv.DictReader(open('data/full_ks.csv'))}; out=get('samp'); print('stars',len(CAND),'Ks',len(KS))
    for s in CAND:
        if s in out: continue
        t=B[s]; r=el[(s,t['st'])]; v,jd,sg,V=visits(vis,t['ap']); plx=F(r['parallax']); MK=KS.get(s,np.nan)+5*math.log10(plx/100); M1=float(mann(MK)) if 4.5<MK<11 else t['M1']; giant=bool(MK<2.0); res=[]
        for seed in(1,2):
            rng=np.random.default_rng(seed); p=Post(r,jd,V,sg); Y0=np.vstack([np.zeros((1,p.d)),rng.normal(size=(8000,p.d))]); e={}
            nm=.5*p.d*np.log(2*np.pi)
            for sgn in(1,-1): c,ok=p.chi(Y0,float(sgn)); o=np.argsort(c+(Y0**2).sum(1)+1e9*~ok)[:4]; st=[np.zeros(p.d)]+[Y0[i] for i in o]; e[sgn]=(p.run(float(sgn),sgn,st,rng),st)
            sgn=max(e,key=lambda k:e[k][0][3]); a,st=e[sgn]; j=p.run(None,sgn,st,rng); tw=max(p.run(float(sgn*f),sgn,st[:3],rng,2000,4)[3] for f in(.4,.5,.6,.7)); D=V-(V@p.w)/p.w.sum(); l0=-.5*(D*D)@p.w; f=j[0][:,p.d]; fh=(j[1]*f).sum(); sf=np.sqrt((j[1]*(f-fh)**2).sum()); X=par(a[0][:,:p.d],p.v,p.A); q15={}
            for lab,fr in(('m',.2 if giant else .1),('m15',.2 if giant else .15)): q15[lab]=list(wq(m2dark(np.maximum(X[:,0]/np.maximum(X[:,1],1e-9),1e-9),np.maximum(X[:,5],.05),np.maximum(rng.normal(M1,fr*M1,len(X)),.03)),a[1],[2.3,15.9,50,84.1,97.7]))
            c1=p.chi(a[0],float(sgn))[0]; res.append(dict(q15,ess=a[2],essf=j[2],gain=a[3]-nm-l0,opp=min(a[3]-e[-sgn][0][3],1e6),ltwin=a[3]-tw,f=fh,sf=sf,p1=float(X2.sf(c1[a[1]>0].min(),max(len(V)-1,1))),P=(a[1]*X[:,5]).sum()))
        z=res[0]; line=bool(z['gain']>=8 and abs(z['f']-1)<=2*z['sf'] and z['sf']<=.25 and z['p1']>1e-3); out[s]=dict(res=res,ap=t['ap'],S=t['S'],st=t['st'],sgn=sgn,n=len(V),M1=M1,M1gaia=t['M1'],MK=MK,giant=giant,line=line,group=group(s),D=t['D'],sig=t['sig']); save('samp',out)
        print(s,t['ap'],group(s),'M1 %.2f->%.2f'%(t['M1'],M1),'giant' if giant else '','gain %.0f f %.3f+-%.3f / %.3f+-%.3f tw %.1f p %.1e'%(z['gain'],z['f'],z['sf'],res[1]['f'],res[1]['sf'],z['ltwin'],z['p1']),'M '+' '.join('%.0f'%x for x in z['m']),'ess %.0f'%min(z['ess'],z['essf']),'LINE' if line else 'FAILS',flush=True)
    print('RESULT samp',len(out))
S=get('samp'); LIST=[s for s in S if group(s)!='no list' or S[s]['res'][0]['m'][2]<80]
if step=='two':
    sys.path.insert(0,'check2'); from npc_vel import ens,orbit,groups; out=get('two')
    for s in LIST:
        if s in out: continue
        v,jd,sg,V=visits(vis,B[s]['ap']); o=np.argsort(jd); jd,sg,V=jd[o],sg[o],V[o]; mu,L,_=orbit(el[(s,B[s]['st'])]); rng=np.random.default_rng(8); cf,_=ens(S[s]['sgn'],1,mu,L,jd,V,sg,rng,ns=1600); g=groups(jd); out[s]=dict(f2=float(cf[:,7].mean()),sf2=float(cf[:,7].std()),ng=int(g.max()+1),jd=list(jd),v=list(V),sg=list(sg),g=[int(x) for x in g]); save('two',out); print(s,B[s]['ap'],'epochs',out[s]['ng'],'f2 %.2f+-%.2f'%(out[s]['f2'],out[s]['sf2']),flush=True)
    print('RESULT two',len(out),'of',len(LIST))
if step=='swap':
    sys.path.insert(0,'check3'); import c3_lib as C; src=open('check3/c3_swap.py').read(); ns=dict(np=np,X2=X2); exec(src[src.index('FG='):src.index('vis,el,R,T=load()')],ns); line=ns['line']; import time; v3,e3,R3,T3=C.load(); out=get('swap'); pr=[(r['gaia_dr4'],C.prior(e3[(r['gaia_dr4'],T3[(r['set'],r['gaia_dr4'])]['st'])])) for r in R3]
    for s in LIST:
        if s in out: continue
        t0=time.time(); v,jd,e,V=C.good(v3,B[s]['ap']); rng=np.random.default_rng(9); k=N=0; w=1/e**2
        for s2,(mu,L) in pr:
            if s2==s: continue
            for j in range(3):
                X=mu+rng.normal(size=(3000,L.shape[1]))@L.T; X=X[(X[:,0]>0)&(X[:,1]>0)&(X[:,3]<.985)&(X[:,3]>=0)&(X[:,5]>.3*mu[5])]
                if len(X)<100: break
                if j: X[:,6]+=rng.uniform(0,mu[5])
                M=C.rv(X,jd); m0=M-(M@w)[:,None]/w.sum()
                if math.sqrt(np.median((m0**2)@w))<3: continue
                N+=1; k+=int(line(M.astype(np.float32),V,e))
        out[s]=[k,N]; save('swap',out); print(s,B[s]['ap'],f'{k}/{N} = {100*k/max(N,1):.1f} +- {100*math.sqrt(k+1)/max(N,1):.1f} percent, {time.time()-t0:.0f} s',flush=True)
    print('RESULT swap',len(out),'of',len(LIST))
