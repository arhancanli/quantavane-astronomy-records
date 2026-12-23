# which events have SNR>=8 both before and after the Kerr-ISCO frequency of the final hole? uses catalogue masses/SNR and off-source noise only
import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import json,model as m,numpy as np,jax,jax.numpy as jnp,os
G=m.Grid(); wf=jax.jit(m.make(G)); T=json.load(open(m.H+'/data/targets.json')); z=np.load(m.H+'/data/strain/GW250114_082203_L1.npz'); P,k=m.psd(z['x'],int(z['fs']),float(z['t0']),1420878141.2,G); iS=np.where((G.f>=20)&(G.f<1000),1/P,0)
for d in T:
    Mc=(d['m1']*d['m2'])**.6/(d['m1']+d['m2'])**.2; q=d['m2']/d['m1']; h=np.array(wf(jnp.array([Mc,q,0.,0.,0.,0.]))[0]); fi=float(m.get_cutoff_fMs(d['m1'],d['m2'],0.,0.)[3])/((d['m1']+d['m2'])*m.MT); w=abs(h)**2*iS; a=w[G.f<fi].sum()/w.sum()
    d.update(Mc=Mc,q=q,fisco=fi,insp=d['snr']*a**.5,post=d['snr']*(1-a)**.5); d['pass']=bool(d['insp']>=8 and d['post']>=8)
    print(d['group'],d['name'],'M=%.0f f_isco=%.0f snr=%.1f insp=%.1f post=%.1f'%(d['m1']+d['m2'],fi,d['snr'],d['insp'],d['post']),'PASS' if d['pass'] else '')
json.dump(T,open(m.H+'/data/targets.json','w'),indent=0)
