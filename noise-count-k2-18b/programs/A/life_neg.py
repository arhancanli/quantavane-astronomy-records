import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
from life_vec import lines
R=ROOT
pg,o=lines('2609.05264',27); s=.72; G=(.2431,.2432,.2431)
# panel: y range (pt), x labels at major ticks, y labels
for name,box,xl,yl in [('GJ1214b',(71,209),[5,6,7,8,9,10,11,12],[1.38,1.36,1.34,1.32]),('L168-9b',(299,435),[5,6,7,8,9,10,11,12],[.08,.07,.06,.05,.04,.03]),('GJ367b',(515,656),[6,7,8,9,10,11],[.03,.025,.02,.015,.01])]:
    q=[a for a in o if a[0]=='l' and box[0]<=min(a[4],a[6]) and max(a[4],a[6])<=box[1]]
    xt=sorted({round(a[3],2) for a in q if a[1]==(0,0,0) and abs(a[3]-a[5])<.01 and 2<abs(a[4]-a[6])<6}); yt=sorted({round(a[4],2) for a in q if a[1]==(0,0,0) and abs(a[4]-a[6])<.01 and 2<abs(a[3]-a[5])<6})
    print(name,'ticks',len(xt),xt,len(yt),yt)
    if len(xt)<2: continue
    xt=xt[-len(xl):] if name!='GJ1214b' else xt; 
    if len(xt)!=len(xl): print('x mismatch'); xl=xl[-len(xt):]
    yt=yt[:len(yl)]; X=lambda p:xl[0]+(p-xt[0])/(xt[-1]-xt[0])*(xl[-1]-xl[0]); Y=lambda p:1e4*(yl[0]+(p-yt[0])/(yt[-1]-yt[0])*(yl[len(yt)-1]-yl[0]))
    H=[a for a in q if a[1]==G and abs(a[2]-.84)<.03 and abs(a[4]-a[6])<.01 and a[5]-a[3]>3]; V=[a for a in o if a[0]=='l' and a[1]==G and abs(a[2]-.84)<.03 and abs(a[3]-a[5])<.01]
    out=[]
    for h in H:
        xc=(h[3]+h[5])/2; v=[u for u in V if abs(u[3]-xc)<.15 and min(u[4],u[6])-.1<=h[4]<=max(u[4],u[6])+.1]
        if v: u=v[0]; y=Y(h[4]); out.append((X(xc),(X(h[5])-X(h[3]))/2,y,max(Y(min(u[4],u[6]))-y,y-Y(max(u[4],u[6])))))
    k=sorted(p[1] for p in out)[len(out)//2]; e=sorted(p[3] for p in out)[len(out)//2]; print('dropped',[tuple(round(x,2) for x in p) for p in out if p[1]<.6*k or p[3]<.25*e]); out=sorted(p for p in out if p[1]>=.6*k and p[3]>=.25*e); w=[1/p[3]**2 for p in out]; m=sum(a*p[2] for a,p in zip(w,out))/sum(w); print(name,len(out),'chi2 flat %.1f'%sum(a*(p[2]-m)**2 for a,p in zip(w,out)),'range %.2f %.2f'%(out[0][0],out[-1][0]))
    open(R+f'data/spec_{name}_one.csv','w').write('wl_um,half_um,depth_ppm,err_ppm\n'+''.join('%.4f,%.4f,%.2f,%.2f\n'%p for p in out))
