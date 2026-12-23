# on-source runs. Control events (published by the LVK) may be run any time; group o4c is locked until RULE.md is frozen (sha256 in data/rule_frozen.txt)
import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import json,os,hashlib,time,numpy as np,run as R
H=R.m.H; T={d['name']:d for d in json.load(open(H+'/data/targets.json'))}
def one(n,ifos=('H1','L1'),tag='',nb=300,ns=700):
    d=T[n]; fn=f'{H}/data/on/{n}{tag}.npz'
    if os.path.exists(fn): return fn
    if d['group']=='o4c':
        z=open(H+'/data/rule_frozen.txt').read().split()[0]; assert hashlib.sha256(open(H+'/RULE.md','rb').read()).hexdigest()==z,'RULE not frozen'
    P=R.prep(n,d['gps'],ifos); D=[];I=[]
    for i in ifos: x,fs,t0,S,iS,k=P[i]; s,tp=R.m.seg(x,fs,t0,d['gps'],R.G); D.append(s); I.append(iS)
    t=time.time(); o=R.sample(np.array(D),np.array(I),[d['Mc'],d['q'],0,0],nb=nb,ns=ns,tw=.12,seed=11); os.makedirs(H+'/data/on',exist_ok=True)
    np.savez_compressed(fn,s=o['s'][::5].astype(np.float32),lp=o['lp'][::5],r2=o['r2'][::5].astype(np.float32),rhat=o['rhat'],acc=o['acc']); return fn
if __name__=='__main__':
    for n in sys.argv[1:]:
        t=time.time(); f=one(n); z=np.load(f); s=z['s']; r=np.sqrt(z['r2']); j=z['lp'].argmax()
        print(n,'df',R.q(s[:,4]),'dtau',R.q(s[:,5]),'Mc',R.q(s[:,0]),'q',R.q(s[:,1]),'chi1',R.q(s[:,2]),'SNR H %.1f L %.1f'%tuple(r[j][:2]),'rhat %.2f'%z['rhat'].max(),'%.0fs'%(time.time()-t),flush=True)
