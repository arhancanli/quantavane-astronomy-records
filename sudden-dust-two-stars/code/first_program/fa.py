"""false alarms and completeness on whole control pixels: data/pix_*.pkl"""
import sys,glob,pickle,numpy as np,warnings,json; warnings.filterwarnings('ignore'); D0='collisions/'; sys.path.insert(0,D0+'code'); from strict import *
rng=np.random.default_rng(5); tot={}; A=lambda k,v: tot.__setitem__(k,tot.get(k,0)+v); inj={}
for f in sorted(glob.glob(D0+"data/pix_"+(sys.argv[2] if len(sys.argv)>2 else "*")+".pkl")):
    D,_=pickle.load(open(f,'rb')); S=core.screen(D); Q=[q for q in strict(D,S) if not q['why']]; good=(np.isfinite(D['M2']).sum(1)>=6)&(np.abs(D['a1']-D['a2'])<.15)&(D['j']-D['k']<1.); A('stars',good.sum()); A('pass',len(Q)); A('pass_hot',sum(q['kind']=='hot' for q in Q)); A('pass U<.5',sum(q['U']<.5 for q in Q))
    print(f[-9:-4],len(good),good.sum(),'loose',len(S),'strict',len(Q)); [print('   ',show(q)) for q in sorted(Q,key=lambda q:-q['sig'])[:int(sys.argv[1])]]
    for t in range(2):   # random order of the visits, each star its own
        E={**D}; p=np.argsort(rng.random((len(good),22)),1)+1
        for k in ('M1','M2','E1','E2'): x=D[k].copy(); x[:,1:]=np.take_along_axis(D[k],p,1); E[k]=x
        q=[q for q in strict(E,core.screen(E)) if not q['why']]; A('shuffled stars',good.sum()); A('shuffled pass',len(q)); A('shuffled pass class1',sum(z['cl']==1 for z in q))
    c=np.where(good&(D['j']-D['k']>.2)&(D['M2'].copy()==D['M2']).any(1))[0]; c=rng.choice(c,min(3000,len(c)),replace=False); E={k:(D[k][c].copy() if k not in('T','Z') else D[k]) for k in D}; fr=rng.choice([.1,.2,.4,.8],len(c)); on=rng.integers(4,19,len(c)); t=np.arange(23)
    b=2*900.; x=lambda l:14387.77/(l*900.); r=(3.3526/4.6028)**3*(np.exp(x(3.3526))-1)/(np.exp(x(4.6028))-1)
    dec=np.where(t[None]>=on[:,None],np.exp(-(t[None]-on[:,None])/4.),0); f2=fr[:,None]*dec; f1=f2/r*(core.F2*10**(-.4*E['a2'])/(core.F1*10**(-.4*E['a1'])))[:,None]
    E['M1']=E['M1']-2.5*np.log10(1+f1); E['M2']=E['M2']-2.5*np.log10(1+f2); ok={q['i'] for q in strict(E,core.screen(E)) if not q['why'] and q['cl']==1}
    for i in range(len(c)):
        k=(float(fr[i]),int(np.clip(E['a2'][i],8,15.4))); v=inj.setdefault(k,[0,0]); v[0]+=1; v[1]+=i in ok
print(tot); print('completeness (rows = rise in W2 flux, columns = W2 mag 8..15)')
for fr in (.1,.2,.4,.8): print(fr,' '.join('%3.0f%%(%d)'%(100*inj[(fr,m)][1]/inj[(fr,m)][0],inj[(fr,m)][0]) if (fr,m) in inj else '-' for m in range(8,16)))
json.dump(dict(tot={k:int(v) for k,v in tot.items()},inj={f'{a}_{b}':v for (a,b),v in inj.items()}),open(D0+'results/fa_'+(sys.argv[2] if len(sys.argv)>2 else "all")+'.json','w'))
