"""Is the hydrogen line in the raw red (RP) spectra of the single visits, in the first half of them and in the second? No instrument model of GaiaXPy: only the nominal wavelength scale. Rule: RULE_split.md.
usage: python xp_split.py      reads data/xp_epochs_rp.npz, writes results/xp_split.json"""
import os,json,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); P=lambda *a: os.path.join(H,'..',*a); z=np.load(P('data','xp_epochs_rp.npz')); ids=[str(i) for i in z['ids']]; G=np.arange(640,763,3.); rng=np.random.default_rng(7); D={}
for i,n,c in zip(ids,z['names'],z['classes']):
    w,f,t=z['w_'+i],z['f_'+i],z['t_'+i]; tot=np.nansum(f,1); m=np.median(tot); k=(tot>.3*m)&(tot<3*m); R=[]
    for x,y in zip(w[k],f[k]): o=np.argsort(x); r=np.interp(G,x[o],y[o]); R.append(r/r[G>=676].mean())
    D[i]=(str(n),str(c),np.array(R)[np.argsort(t[k])],int((~k).sum()))
def line(R): s=np.median(R,0); return s[(G>=650)&(G<=666)].mean()/s[(G>=676)&(G<=700)].mean()
base=float(np.mean([line(v[2]) for v in D.values() if v[1]=='DQ'])); out={}
for i,(n,c,R,b) in D.items():
    h=len(R)//2; q=dict(name=n,kind=c,visits=len(R),dropped=b)
    for k,S in (('all',R),('first half',R[:h]),('second half',R[h:])): q[k]=[float(line(S)/base-1),float(np.std([line(S[rng.integers(0,len(S),len(S))])/base for _ in range(500)]))]
    out[i]=q
json.dump(dict(base=base,stars=out),open(P('results','xp_split.json'),'w'),indent=1); print('RESULT xp_split',len(out))
