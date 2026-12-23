"""Program B, step 4: is there light at the slower spins that the two-pole readings need, and how well does the second wave keep time?
Writes results/b_extra.json. usage: python b_extra.py"""
import json,os,sys,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import b_tools as A
R=os.path.join(A.H,'..','results',''); B=json.load(open(R+'b_clock.json')); w=B['f0']; n=B['lines']['second'][0]; L=A.curves(); O={}
for nm,f in (('w/2',w/2),('(w+n)/2',(w+n)/2),('(w-n)/2',(w-n)/2)):
    v=[]
    for s,q in L.items():
        if s==7: continue
        c,C,_=A.lin(q['t'],q['r'],[w,2*w,n,w-n,f],q['w']); v.append((float(np.hypot(c[9],c[10])),float(np.sqrt(C[9,9])),s))
    O[nm]=dict(frequency=f,minutes=1440/f,largest=max(v)[0],error=float(np.median([x[1] for x in v])),sector=max(v)[2]); print(nm,O[nm])
ph=[]
for s,q in L.items():
    c,C,_=A.lin(q['t'],q['r'],[w,2*w,n] if s>7 else [w,n],q['w']); k=5 if s>7 else 3; ph.append((s,float((np.arctan2(c[k+1],c[k])/A.tau-n*3618.9)%1),float(np.sqrt(C[k,k])/np.hypot(c[k],c[k+1])/A.tau)))
# best single period near n: the largest distance of a sector from it, in turns
t=np.array([np.average(L[s]['t'],weights=L[s]['w']**2) for s,_,_ in ph]); best=(9,0)
raw=[]
for (s,_,e),tm in zip(ph,t): q=L[s]; c,C,_=A.lin(q['t'],q['r'],[w,2*w,n] if s>7 else [w,n],q['w']); k=5 if s>7 else 3; p=np.arctan2(c[k+1],c[k])/A.tau; raw.append((round(tm*n-p)+p)/n)
raw=np.array(raw); e=np.array([x[2] for x in ph])
for f in np.arange(n-.006,n+.006,2e-6):
    x=raw*f; x=x-np.round(x); z=np.exp(2j*np.pi*x); m=np.angle((z/e**2).sum())/2/np.pi; d=(x-m+.5)%1-.5; c2=((d/e)**2).sum()
    if best[0]==9 or c2<best[0]: best=(c2,f,d)
O['second']=dict(chi2=float(best[0]),freedom=len(raw)-2,frequency=float(best[1]),drift={int(s):float(x) for (s,_,_),x in zip(ph,best[2])},largest_drift=float(np.abs(best[2]).max())); print(O['second'])
json.dump(O,open(R+'b_extra.json','w'),indent=1); print('RESULT b_extra')
