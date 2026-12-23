"""Species curves of Fig. 3 of arXiv 2504.12267 (authors' own templates) -> csv"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,collections; sys.path.insert(0,ROOT+'A')
from life_vec import lines
R=ROOT
pg,o=lines('2504.12267',6)
f=.6 # 120 dpi -> pt
c=collections.Counter((a[0],a[1],round(a[2] or 0,2)) for a in o if a[0]=='l' and a[4]>430)
for k,v in c.most_common(9): print(k,v)
xt=sorted({round(a[3],3) for a in o if a[0]=='l' and a[1]==(0,0,0) and abs(a[3]-a[5])<.01 and 2<abs(a[4]-a[6])<9 and a[4]>600}); yt=sorted({round(a[4],3) for a in o if a[0]=='l' and a[1]==(0,0,0) and abs(a[4]-a[6])<.01 and 2<abs(a[3]-a[5])<9 and 440<a[4]<620 and a[3]<110})
print('xt',xt,'yt',yt)
X=lambda p:6+(p-xt[0])/(xt[-1]-xt[0])*(12-6); Y=lambda p:.31-(p-yt[0])/(yt[-1]-yt[0])*(.31-.25)
for k,v in c.most_common(9):
    if v<300: continue
    seg=[a for a in o if (a[0],a[1],round(a[2] or 0,2))==k and a[4]>430]
    P=sorted({(round(X(a[3]),4),round(Y(a[4])*1e4,3)) for a in seg}|{(round(X(a[5]),4),round(Y(a[6])*1e4,3)) for a in seg})
    n='_'.join('%.2f'%q for q in k[1]); print(n,len(P),P[0],P[-1],'max',max(P,key=lambda q:q[1])); open(R+f'data/fig3_{n}.csv','w').write(''.join('%.4f,%.3f\n'%p for p in P))
