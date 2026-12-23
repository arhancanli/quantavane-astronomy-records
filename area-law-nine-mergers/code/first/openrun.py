# fits the nine events and four near misses (saves, prints no area); runs only if data/OPEN exists
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from area import *
assert os.path.exists(HA+'/data/OPEN'),'closed'; NM='GW250827_012757 GW250904_134952 GW250712_142532 GW250204_055259'.split()
for n in N9+NM:
    fn=f'{HA}/data/on_{n}.npz'
    if os.path.exists(fn): continue
    core.Det.white.__defaults__[0].clear(); d=load(n); o=analyse(d,TG[n]['Mc']*(1+TG[n]['z']),np.random.default_rng(11)); np.savez_compressed(fn,**o); print(n,'loudness',o['snr'].round(1),'before the cut',round(o['snrP40'],1),round(o['snrP0'],1),'ring',{s:round(float(np.sqrt((o[f'snrR{s:g}']**2).sum())),1) for s in STARTS},'drift',round(o['rh40'],2),round(o['rh0'],2),flush=True)
print('RESULT',sum(os.path.exists(f'{HA}/data/on_{n}.npz') for n in N9),'of 9;',sum(os.path.exists(f'{HA}/data/on_{n}.npz') for n in NM),'of 4 near misses',time.ctime())
