"""The headline limits of the heavy mergers with 200 000 artificial catalogues instead of 4000. python hq_converged.py"""
import os,numpy as np
from importlib import util
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; s_=util.spec_from_file_location('hq_sum',D+'code/hq_sum.py'); S=util.module_from_spec(s_); s_.loader.exec_module(S)
for tag,L in (('all 15',S.LATER),('two loudest',S.TWO),('other 13',[n for n in S.LATER if n not in S.TWO])):
    T=0; U=0; o=0
    for i,n in enumerate(L): X=S.load(n)[0][:,:,S.IA].astype(np.float32); T=T+X[np.random.default_rng(400+i).integers(len(X),size=200000)]; U=U+X[np.random.default_rng(900+i).integers(len(X),size=2000),0]; o+=float(np.load(D+f'sealed/{n}.npz')['L'][S.IA])
    e=np.percentile([S.cls(T,u,.05) for u in U[:400]],[50,16,84]); print('%s: chance of noise %.4f, limits 90 per cent %.4f, 95 per cent %.4f; noise alone, 95 per cent: %.3f (%.3f-%.3f); as empty with an echo of 1.07: %.1e'%(tag,np.mean(T[:,0]>=o),S.cls(T,o,.1),S.cls(T,o,.05),*e,np.mean(T[:,5]<=o)),flush=True)
print('RESULT converged')
