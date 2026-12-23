"""which shuffled series pass? by brightness (three pixels) and the same shuffle on the VarWISE list"""
import sys,glob,pickle,json,numpy as np,warnings; warnings.filterwarnings('ignore'); D0='collisions/'; sys.path.insert(0,D0+'code'); from strict import *; from judge import load,series
rng=np.random.default_rng(9); H={}; N={}
for p in [int(x) for x in sys.argv[1:] if x!="vw"]:
    D,_=pickle.load(open(D0+f'data/pix_{p}.pkl','rb')); g=(np.isfinite(D['M2']).sum(1)>=6)&(np.abs(D['a1']-D['a2'])<.15)&(D['j']-D['k']<1.); E={**D}; q=np.argsort(rng.random((len(g),22)),1)+1
    for k in ('M1','M2','E1','E2'): x=D[k].copy(); x[:,1:]=np.take_along_axis(D[k],q,1); E[k]=x
    b=np.digitize(D['a2'],[12,13,14,14.5]); [N.__setitem__(k,N.get(k,0)+int((g&(b==k)).sum())) for k in range(5)]
    for z in strict(E,core.screen(E)):
        if not z['why']: k=int(b[z['i']]); H.setdefault(k,[]).append((z['kind'],round(z['sig'],1)))
for k in range(5) if "vw" not in sys.argv else (): print('W2',['<12','12-13','13-14','14-14.5','>14.5'][k],'stars',N[k],'shuffled passes',len(H.get(k,[])),'hot',sum(a=='hot' for a,_ in H.get(k,[])),'sig>=12',sum(s>=12 for _,s in H.get(k,[])))
n=np_=r=0; SG=[]
for l,f in () if "vw" not in sys.argv else (('vwlist.csv','neoV.csv'),('vwlistB.csv','neoVB.csv')):
    X=load(D0+'data/'+f); import json as js; PS={int(q['cntr']) for q in js.load(open(D0+'data/'+('jV.json' if f=='neoV.csv' else 'jVB.json'))) if not q['why']}; print(f,'own passes left out',len(PS&set(X)))
    for i,a in X.items():
        s=series(a)
        if len(s)<8 or i in PS: continue
        n+=1
        for _ in range(4):
            t=s.copy(); o=rng.permutation(len(s)); t[:,1:]=s[o,1:]; D=fromseries(t,np.nanmedian(a[:,5]),np.nanmedian(a[:,6])); D['j'][0]=.5; D['k'][0]=0; Q=strict(D,core.screen(D),kcol=False); np_+=bool(Q and not Q[0]['why']); SG.append(Q[0]['sig'] if Q and not Q[0]['why'] else 0); r+=1
if n: print("VarWISE list:  stars",n,"shuffled series",r,"passes",np_)

SG=np.array(SG); print('stars that do not pass, one order each: expected passes', {k:round(float((SG>=k).sum())/r*n,2) for k in (7,15,30,40,50)})
