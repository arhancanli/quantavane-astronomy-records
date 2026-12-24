"""Strain (OSDF) and posterior samples (Zenodo, 10 s between requests) of GW190521 and the later heavy mergers. One process, two threads. python hq_fetch.py"""
import sys,os,json,threading,time,numpy as np,h5py
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; sys.path.insert(0,D+'../code/first'); sys.argv=['x']
import strain_fetch as O
src=open(D+'../code/first/echo_post_fetch.py').read(); exec(src[src.index('class Remote'):src.index("C=('final_mass'")],globals().update(io=__import__('io'),urllib=__import__('urllib.request')) or globals())
EV=json.load(open(D+'data/events.json')); C=['mass_1','mass_2','a_1','a_2','tilt_1','tilt_2','phi_12','phi_jl','theta_jn','psi','ra','dec','phase','geocent_time','luminosity_distance','chi_eff','redshift','final_mass','final_spin','network_matched_filter_snr','network_optimal_snr','log_likelihood']
def strain():
    for n,e in EV.items():
        for d in e['det']:
            for k in range(3):
                try: print('STRAIN',n,d,O.fetch(n,e['gps'],d,out=D+'strain'),flush=True); break
                except Exception as x: print('STRAIN',n,d,'FAIL',repr(x)[:120],flush=True); time.sleep(5)
def post():
    for n,e in EV.items():
        try:
            r=Remote(e['url']); f=h5py.File(r,'r'); T=[k for k in f if k.startswith('C0')]; x=[t for t in T if 'XPHM' in t]; s=[t for t in T if 'NRSur' in t] or [t for t in T if 'Mixed' in t] or [t for t in T if 'v5PHM' in t]; info=dict(tables=T)
            for tag,L in (('x',x),('s',s)):
                fn=f'{D}post/{n}_{tag}.npz'
                if os.path.exists(fn) or not L: 
                    if not L: print('POST',n,tag,'no table, has',T,flush=True)
                    continue
                t=L[0]; d=f[t]['posterior_samples']; N=len(d); I=d.dtype.itemsize; off=d.id.get_offset(); m=min(600,N//2); X=[]
                for a in ((N-m)//4,(3*(N-m))//4): X.append(np.frombuffer(r.get(off+a*I,off+(a+m)*I-1)[0],dtype=d.dtype) if off is not None and d.chunks is None else d[a:a+m])
                y=np.concatenate(X); c={k:np.asarray(y[k],float) for k in C if k in y.dtype.names}; mt={}
                for p in ('meta_data/meta_data','config_file/config','meta_data/sampler'):
                    try:
                        g=f[t][p]
                        for k in g:
                            if any(q in k.lower() for q in ('f_ref','f_low','reference_frequency','reference-frequency','minimum_frequency','minimum-frequency','approximant','start_frequency')): mt[k]=str(np.asarray(g[k]).ravel()[:1])
                    except Exception as z: mt[p]='-'
                np.savez(fn,table=t,meta=json.dumps(mt),n=N,**c); q=np.percentile(c['final_spin'],[5,50,95]) if 'final_spin' in c else [0]*3; w=np.percentile(c['final_mass'],[5,50,95]) if 'final_mass' in c else [0]*3
                print('POST',n,tag,t,'rows',len(y),'of',N,'requests',r.n,'spin %.2f (%.2f-%.2f) M %.0f (%.0f-%.0f)'%(q[1],q[0],q[2],w[1],w[0],w[2]),'missing',[k for k in C if k not in c],mt,flush=True)
        except Exception as x: print('POST',n,'FAILED',type(x).__name__,str(x)[:160],flush=True)
a=threading.Thread(target=strain); b=threading.Thread(target=post); a.start(); b.start(); a.join(); b.join(); print('RESULT fetch: strain',len(os.listdir(D+'strain')),'posteriors',len(os.listdir(D+'post')))
