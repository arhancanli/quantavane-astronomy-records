import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import de2,numpy as np
d=de2.sn_dovekie(lambda s,z:s==10); q=de2.sn_panplus(lambda s,z:s!=10); print('SNe',len(d[0]),len(q[0]),'zero points',len(set(d[0][:,3])),len(set(q[0][:,3])))
for c in('spa','desi'): print(c,'PRIMARY program 2 S=%.2f'%de2.score([d,q],True,c,dw=.06,dwa=.12,verbose=1),flush=True)
print('DES alone S=%.2f'%de2.score([d],True,'spa',dw=.1,dwa=.2)); print('others alone S=%.2f'%de2.score([q],True,'spa',dw=.1,dwa=.2)); print('RESULT final2 done')
