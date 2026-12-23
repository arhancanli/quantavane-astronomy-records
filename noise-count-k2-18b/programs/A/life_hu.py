import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
from life_vec import lines
R=ROOT
pg,o=lines('2507.12622',11)
xt=sorted({round(a[3],2) for a in o if a[0]=='l' and abs(a[3]-a[5])<.01 and 2<abs(a[4]-a[6])<9 and a[1]==(.149,.149,.149)}); yt=sorted({round(a[4],2) for a in o if a[0]=='l' and abs(a[4]-a[6])<.01 and 2<abs(a[3]-a[5])<9 and a[1]==(.149,.149,.149)})
print(xt,yt); W=[(float(w[4]),(w[0]+w[2])/2) for w in pg.get_text('words') if w[4] in('1','2','3','4','5') and abs((w[1]+w[3])/2-385)<8]; print(W)
xm=[(v,min(xt,key=lambda t:abs(t-p))) for v,p in W]; X=lambda p:xm[0][0]+(p-xm[0][1])/(xm[-1][1]-xm[0][1])*(xm[-1][0]-xm[0][0]); Y=lambda p:3150-(p-95.28)/(372.18-95.28)*500
print('y ticks',len(yt),'x',[(v,round(X(q),3)) for v,q in xm]); out=[]
for c,det in (((.302,.302,.302),0),((0,0,0),1)):
    v=[a for a in o if a[0]=='l' and a[1]==c and abs((a[2] or 0)-1.19)<.02 and abs(a[3]-a[5])<.005 and abs(a[4]-a[6])>3]
    g={}
    for a in v: g.setdefault(round(a[3],1),[]).extend([a[4],a[6]])
    v=[(round(X(k),4),(Y(min(q))+Y(max(q)))/2,(Y(min(q))-Y(max(q)))/2) for k,q in g.items()]; print(det,len(v),v[:2],v[-1]); out+=[(x,.02,y,e,det) for x,y,e in v]
open(R+'data/hu_fig4.csv','w').write(''.join('%.4f,%.3f,%.2f,%.2f,%d\n'%q for q in sorted(out)))
