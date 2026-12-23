"""Turn vector coordinates into spectra; check against published chi2 of a flat line."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,re; sys.path.insert(0,ROOT+'A')
from life_vec import lines
import math
R=ROOT
def axis(pg,vals,sel,horiz):
    """tick label centres -> linear fit"""
    pts=[]
    for x in pg.get_text('words'):
        if x[4] in vals and sel(x): pts.append((float(x[4]),(x[0]+x[2])/2 if horiz else (x[1]+x[3])/2))
    return sorted(pts)
def ticks(o,horiz,lo,hi):
    out=set()
    for k,c,w,x0,y0,x1,y1 in o:
        if k=='l' and c==(0,0,0):
            if horiz and abs(x0-x1)<.01 and 2<abs(y0-y1)<9 and lo<max(y0,y1)<hi: out.add(round(x0,3))
            if not horiz and abs(y0-y1)<.01 and 2<abs(x0-x1)<9 and lo<min(x0,x1)<hi: out.add(round(y0,3))
    return sorted(out)
def fit(p):  # least squares value=a+b*pix
    n=len(p); mx=sum(q for _,q in p)/n; my=sum(v for v,_ in p)/n
    b=sum((q-mx)*(v-my) for v,q in p)/sum((q-mx)**2 for _,q in p); return my-b*mx,b
def match(vals,pos):  # each label takes nearest tick
    return [(v,min(pos,key=lambda t:abs(t-p))) for v,p in vals]
def points(o,col,w,xf,yf,ybox):
    H=[];V=[]
    for k,c,wd,x0,y0,x1,y1 in o:
        if k=='l' and c==col and abs((wd or 0)-w)<.03:
            if not(ybox[0]<(y0+y1)/2<ybox[1] or abs(x0-x1)<.01): continue
            (H if abs(y0-y1)<.01 else V).append((x0,y0,x1,y1))
    out=[]
    for x0,y0,x1,y1 in H:
        xc=(x0+x1)/2; v=[q for q in V if abs(q[0]-xc)<.06 and min(q[1],q[3])-.05<=y0<=max(q[1],q[3])+.05]
        if not v: continue
        q=max(v,key=lambda q:abs(q[1]-q[3])); up=yf[0]+yf[1]*min(q[1],q[3]); dn=yf[0]+yf[1]*max(q[1],q[3]); y=yf[0]+yf[1]*y0
        out.append((xf[0]+xf[1]*xc,abs(xf[1])*abs(x1-x0)/2,y*1e4,max(up-y,y-dn)*1e4,(up-y)*1e4,(y-dn)*1e4))
    return sorted(set(out))
def chi(sp,lo,hi):
    s=[p for p in sp if lo<=p[0]<=hi]; w=[1/p[3]**2 for p in s]; m=sum(a*p[2] for a,p in zip(w,s))/sum(w); return len(s),sum(a*(p[2]-m)**2 for a,p in zip(w,s)),m
J=[('K2-18b','2504.12267',8,[('JExoRES',(.4588,.4392,.702)),('JexoPipe',(.851,.3725,.0078))],1.11,(60,222),(5.7,11.9)),
   ('TOI-270d','2607.00950',17,[('JExoRES',(.2706,.2706,.2706)),('JexoPipe',(.1059,.6196,.4667))],1.11,(310,470),(5.4,11.0)),
   ('TOI-732c','2512.15844',11,[('JExoRES',(.2509,.251,.2509)),('JexoPipe',(.6,.149,.1098))],1.19,(-400,900),(5.7,11.9))]
for name,pdf,pg_,sers,w,yb,rng in J:
    pg,o=lines(pdf,pg_)
    lx=[x for x in pg.get_text('words') if x[4] in('6','7','8','9','10','11','12')]
    base={'K2-18b':228.5,'TOI-270d':473.8,'TOI-732c':297}[name]
    xl=[(float(x[4]),(x[0]+x[2])/2) for x in lx if abs((x[1]+x[3])/2-base)<4]
    yl=[(float(x[4]),(x[1]+x[3])/2) for x in pg.get_text('words') if re.fullmatch(r'0\.\d\d',x[4]) and x[2]<100 and max(yb[0],50)<(x[1]+x[3])/2<min(yb[1],470 if name=="TOI-270d" else 320)]
    xt=ticks(o,True,60,500); yt=ticks(o,False,90,110)
    xf=fit(match(xl,xt)); yf=fit(match(yl,yt))
    print('##',name,len(xl),len(yl),'x res',max(abs(xf[0]+xf[1]*p-v) for v,p in match(xl,xt)),'y res',max(abs(yf[0]+yf[1]*p-v) for v,p in match(yl,yt)))
    for s,c in sers:
        sp=points(o,c,w,xf,yf,yb); sp=[p for p in sp if 5<p[0]<12.1 and .08<p[1]<.2]
        open(R+f'data/spec_{name}_{s}.csv','w').write('wl_um,half_um,depth_ppm,err_ppm,err_up,err_dn\n'+''.join('%.4f,%.4f,%.2f,%.2f,%.2f,%.2f\n'%p for p in sp))
        n,x2,m=chi(sp,*rng); print(s,'all',len(sp),'range',n,'chi2 flat %.1f'%x2,'mean %.0f'%m,'first/last',round(sp[0][0],3),round(sp[-1][0],3))
