"""Side number: second echo with the other sign. python hq_minus_sum.py [test]   writes logs/minus.log and fills the line in the claim file and STATE.md"""
import os,sys,glob,numpy as np
from importlib import util
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; s_=util.spec_from_file_location('hq_sum',D+'code/hq_sum.py'); S=util.module_from_spec(s_); s_.loader.exec_module(S); test=len(sys.argv)>1
L=[n for n in S.LATER if os.path.exists(D+f'out/{n}_bgm.npz') and os.path.exists(D+f'sealed/{n}m.npz')]; assert test or len(L)==15,len(L)
t=S.toys(L,'m')[:,:,S.IA]; Z=[np.load(D+f'sealed/{n}m.npz') for n in L]; o=sum(z['L'] for z in Z); e=np.median([S.cls(t,x,.05) for x in S.toys(L,'m',5000)[:400,0,S.IA]]); line='%d events: chance of noise %.2f, best common size %.2f, limits %.2f (90 per cent) and %.2f (95 per cent; noise alone %.2f); same outcome: %s.'%(len(L),np.mean(t[:,0]>=o[S.IA]),S.best(o),S.cls(t,o[S.IA],.1),S.cls(t,o[S.IA],.05),e,'yes' if .45<=S.cls(t,o[S.IA],.05)<1.07 else 'NO, LOOK')
print(('TEST ' if test else '')+'sign minus, '+line)
if not test:
    for f in (D+'claims/20261224-gw190521-heavy.md',D+'STATE.md'): s=open(f).read(); assert 'SIGNMINUS' in s; open(f,'w').write(s.replace('SIGNMINUS',line))
    print('RESULT minus written')
