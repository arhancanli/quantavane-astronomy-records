"""The main number with all three programs in about a minute, from the public input files (first run get_data.py). python quick_run.py
Settings are a little coarser than in the paper: half the sample in the first program, a wider grid in the second."""
import sys,os,warnings; warnings.filterwarnings('ignore'); R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0]=[os.path.join(R,'analysis','code'),os.path.join(R,'analysis','third','code')]
import de1,de2,refl
def first(): D,Q=de1.telescopes(); A=de1.add(D,Q); return '%.2f (paper -3.10), %d light curves, %d zero points'%(de1.Pred(de1.BAO(),'spa',n=60000,seed=11,keep=20000).score(A)[0],A.n,A.ng)
def second(): return '%.2f (paper -2.95)'%de2.score([de2.sn_dovekie(lambda s,z:s==10),de2.sn_panplus(lambda s,z:s!=10)],True,'spa',dw=.1,dwa=.2)
def third(): d=refl.load('dov'); q=refl.load('pp'); a=refl.Sum(refl.mk(d,d['g']==10),refl.mk(q,q['g']!=10,q['g'])); return '%.2f (paper -3.12)'%refl.score(refl.Post('spa',1),refl.Post('spa',0),a)
for n,f in (('first',first),('second',second),('third',third)): print('ln B, %s program: %s'%(n,f()),flush=True)
