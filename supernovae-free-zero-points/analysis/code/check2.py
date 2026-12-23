# the two programs side by side on the lists as published (one zero point): not the frozen quantity
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import de1,de2,numpy as np
p=de1.Pred(de1.BAO(),'spa'); al=lambda s,z:s>0
for t,f in (('dov',de2.sn_dovekie),('pp',de2.sn_panplus)):
    z,zh,m,C,g,_=de1.load(t); a=p.score(de1.SN(z,zh,m,C,np.zeros(len(z))))[0]; t0=time.time(); b=de2.score([f(al)],False,dw=.1,dwa=.2,verbose=1); print(t,'program 1 S=%.2f  program 2 S=%.2f  (%.0f s)'%(a,b,time.time()-t0),flush=True)
print('RESULT check2 done')
