# simulated mergers in real off-source noise of the same event; usage: sims.py k0 k1 [names]; resumable; one file per simulation, counts printed
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from area import *
O=HA+'/data/sim'; os.makedirs(O,exist_ok=True); k0,k1=int(sys.argv[1]),int(sys.argv[2]); names=sys.argv[3:] or N9; print('START',sys.argv,time.ctime(),flush=True)
for k in range(k0,k1):
    for n in names:
        fn=f'{O}/{n}_{k}.npz'
        if os.path.exists(fn): continue
        t=time.time(); core.Det.white.__defaults__[0].clear(); d=load(n); wv=Wave(T); z=np.load(f'{RD}/data/on_{n}.npz'); snr=float(np.sqrt((z['snr']**2).sum())); rng=np.random.default_rng([k,sum(map(ord,n)),27]); s=draw(n,rng,float(z['best'][0]),np.sqrt(max(snr**2-4,25)),z['snr']/snr,wv); out={}; g=None; msg=[]
        for tr in TR:
            x,yt,dd=signal(d,wv,s,tr); o=analyse(x,s['Mc']*np.exp(rng.normal(0,.03)),np.random.default_rng([k,3]),given=g); g=g or o
            for a,v in o.items(): out[f'{tr}_{a}']=v
            out[f'{tr}_yt']=yt; msg.append('%s %.2f'%(tr,summ(Ly(o,10.,40.,P=g['P40']))[0][1]))
        M=g['Mf']; to=np.array([s['toff']+rng.choice([-1,1])*rng.uniform(3,9) for _ in d])            # the same ring fit where there is no signal at all
        for st in STARTS[:1]: out['N_R10'],out['N_snr'],_=ring(d,to,g['c0'])
        np.savez_compressed(fn+'.tmp.npz',truth=np.array([s['Mc'],s['q'][0],s['c'][0],s['toff']]),**out); os.rename(fn+'.tmp.npz',fn); print(n,k,'q %.2f chi %+.2f'%(s['q'][0],s['c'][0]),'medians',*msg,'rh %.2f'%g['rh40'],'%.0f s'%(time.time()-t),flush=True)
print('RESULT files',len([f for f in os.listdir(O) if f.endswith('.npz') and 'tmp' not in f]),'asked',(k1-k0)*len(names),time.ctime(),flush=True)
