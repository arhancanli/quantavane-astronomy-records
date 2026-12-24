"""Program 2: the template of our paper (one echo, exact barrier, phase factor, IMRPhenomXAS fitted to the merger), unchanged code/map/echo_map.py, on the heavy mergers. python hq_prog2.py run | sum"""
import os,sys,json,numpy as np
from importlib import util
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; os.environ['ECHO_STRAIN']=D+'strain'; q=D+'../code/first/echo_map.py'; s_=util.spec_from_file_location('echo_map',q); M=util.module_from_spec(s_); s_.loader.exec_module(M)
E=json.load(open(D+'data/events.json')); M.EV=E; M.W=D+'p2/'; M.KG=np.arange(-13,13.01,1.); M.FAM=('int+','int-'); M.AG=np.r_[0,.05,.1,.15,.2,.27,.35,.45,.6,.8]; M.AF=np.linspace(0,1,101); M.IREF=.4; os.makedirs(D+'p2/out',exist_ok=True); os.makedirs(D+'p2/sealed',exist_ok=True)
def post(n): z=np.load(D+f'post/{n}_s.npz'); return dict(M=z['final_mass'],a=np.clip(z['final_spin'],.05,.95),m1=float(np.median(z['mass_1'])),m2=float(np.median(z['mass_2'])),chi=float(np.median(z['chi_eff'])),src='samples')
M.post=post
if sys.argv[1]=='run':
    for n in sys.argv[2:] or list(E):
        if len(E[n]['det'])==3: E[n]['det']=E[n]['det'][:2]
        if os.path.exists(D+f'p2/out/{n}.json') and len(sys.argv)<3: continue
        try: M.run(n)
        except KeyError as x: # the last print of echo_map asks for templates that are not run here; everything is saved by then
            if str(x)!="'ext+'": print(n,'FAIL KeyError',x,flush=True); continue
            j=json.load(open(D+f'p2/out/{n}.json')); print('%-18s %s merger found with %.1f (%s in the file) | spin %.2f mass %.0f | loudness of a full first echo (printed unit) %.1f | noise ok %.2f scatter %.2f'%(n,'+'.join(j['dets']),j['snr'],'%.1f'%np.median(np.load(D+f'post/{n}_s.npz')['network_matched_filter_snr']),j['a'],j['M'],j['rho']['int+'],j['good'],j['scatter']),flush=True)
        except Exception as x: print(n,'FAIL',type(x).__name__,str(x)[:150],flush=True)
    print('RESULT program 2 run',len([x for x in os.listdir(D+'p2/out') if x.endswith('.json')]))

if sys.argv[1] in('power','open','open_no231123'): # one common size, distance free in each event (last entry of the depth list), sizes in the PRINTED unit
    L=[n for n in E if n!='GW190521' and not('no231123' in sys.argv[1] and 'GW231123' in n) and os.path.exists(D+f'p2/out/{n}.json')]; NT=4000; AG=M.AG
    def cls(T,t,q):
        c=np.array([(x<=t).mean() for x in T]); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=q)[0]
        if not len(i): return np.inf
        i=i[0]; a,b=np.log(max(r[i-1],2e-4)),np.log(max(r[i],2e-4)); return AG[i-1]+(AG[i]-AG[i-1])*(a-np.log(q))/(a-b)
    for fam in ('int+','int-'):
        T=0; U=0
        for i,n in enumerate(L): b=np.load(D+f'p2/out/{n}.npz')[fam][-1].astype(float); T=T+b[:,np.random.default_rng(100+i).integers(b.shape[1],size=NT)]; U=U+b[:,np.random.default_rng(700+i).integers(b.shape[1],size=NT)]
        e=lambda q:np.percentile(np.minimum([cls(T,x,q) for x in U[0,:500]],1.),[50,16,84]); print('program 2 %s, %d events: no echo: 90%% limit %.2f (%.2f-%.2f), 95%% limit %.2f (%.2f-%.2f)'%(fam,len(L),*e(.1),*e(.05)))
        for k in range(1,len(AG)): p=[(T[0]>=x).mean() for x in U[k,:800]]; print('   planted %.2f: median chance %.4f, below 0.001: %.2f'%(AG[k],np.median(p),np.mean(np.array(p)<.001)))
        if sys.argv[1]!='power':
            S={n:np.load(D+f'p2/sealed/{n}.npz') for n in L}; o=sum(S[n][fam][-1,0] for n in L); l=sum(S[n][fam][-1,1:] for n in L); print('OPENED program 2 %s: chance of noise %.4f | 90%% limit %.3f, 95%% limit %.3f | best common size %.2f (printed unit; twice that in the unit of the claim) | peaks of 6 or more: %s'%(fam,(T[0]>=o).mean(),cls(T,o,.1),cls(T,o,.05),M.AF[l.argmax()],[n for n in L if S[n]['peak']>=6]))
    print('RESULT program 2',sys.argv[1])
