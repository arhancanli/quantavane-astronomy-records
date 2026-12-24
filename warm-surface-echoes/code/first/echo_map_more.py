"""Amendment 1: marks N3 and N4 again with more catalogues and simulations. Never reads the sealed files. python echo_map_more.py"""
import os,glob,numpy as np
from importlib import util
_p=os.path.join(os.path.dirname(os.path.abspath(__file__)),'echo_map_sum.py'); _s=util.spec_from_file_location('ems',_p); S=util.module_from_spec(_s); _s.loader.exec_module(S); M=S.M; KG=S.KG; AG=S.AG; AF=S.AF; W=S.W; ok=True
for fam in ('int+','int-'):
    I=[int(np.argmin(abs(KG-k))) for k in (-13,0,13,25,35)]; T=0; U=0
    for i,n in enumerate(S.NM): L=np.load(W+f'out/{n}.npz')[fam][I].astype(np.float32); T=T+L[:,:,np.random.default_rng(20000+i).integers(M.NB,size=16000)]; U=U+L[:,:,np.random.default_rng(30000+i).integers(M.NB,size=6000)]
    for j,i in enumerate(I): c=[(AG[a],float(np.mean(S.cls(T[j],U[j,a])>=AG[a]))) for a in (4,5,7,8)]; g=min(x[1] for x in c)>=.88; ok&=g; print('N3 again %s k=%g: '%(fam,KG[i])+', '.join('%.2f: %.3f'%x for x in c),'PASS' if g else 'FAIL',flush=True)
D={}
for fn in glob.glob(W+'sim/*_e.npz'): z=np.load(fn); i=int(np.argmin(abs(KG-float(z['depth'])))); D.setdefault(float(z['depth']),[]).append(AF[z['on_int+'][i,1:].argmax()]/float(z['A']))
for k in sorted(D): v=np.array(D[k]); g=.85<=np.median(v)<=1.15; ok&=g; b=[np.median(np.random.default_rng(q).choice(v,len(v))) for q in range(500)]; print('N4 again, echo of 0.3 in raw strain, k=%g: n %d median found/true %.2f +- %.2f (68%% of them: %.2f-%.2f) %s'%(k,len(v),np.median(v),np.std(b),*np.percentile(v,[16,84]),'PASS' if g else 'FAIL'))
print('RESULT marks again','ALL PASS' if ok else 'SOME FAIL')
