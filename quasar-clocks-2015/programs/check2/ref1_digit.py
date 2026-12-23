"""The check program's own reading of figure 8. Calibration on the tick marks/grid, not on the frame; sine by ridge score on the red mask, not least squares."""
import numpy as np, csv, json
from PIL import Image, ImageDraw
from scipy.optimize import minimize
AX=[]
for l in open('code/bhp_axes.txt'):
    w=l.strip().split('|')
    for i in range((len(w)-1)//2): AX.append((w[0],i,w[2*i+1],[float(x) for x in w[2*i+2].split(',')]))
E=list(csv.DictReader(open('data/ephem.csv')))
im={}
def page(p):
    if p not in im: im[p]=np.array(Image.open(f'data/g15fig/{p}_0.png').convert('RGB')).astype(int)
    return im[p]
def frame(a,i):
    dk=a.sum(2)<90; col=i%2; x0,x1=(60,450) if col==0 else (490,890)
    rows=[y for y in range(a.shape[0]) if dk[y,x0+40:x1-30].mean()>.97]; g=[[rows[0]]]
    for y in rows[1:]:
        (g[-1].append(y) if y-g[-1][-1]<3 else g.append([y]))
    g=[np.mean(v) for v in g]; t,b=g[2*(i//2)],g[2*(i//2)+1]
    cols=[x for x in range(x0,x1+16*(col==0)) if dk[int(t)+4:int(b)-3,x].mean()>.95]; h=[[cols[0]]]
    for x in cols[1:]: (h[-1].append(x) if x-h[-1][-1]<3 else h.append([x]))
    return np.mean(h[0]),np.mean(h[-1]),t,b
def ticks(a,l,r,t,b):
    # inner tick marks at the lower frame edge: short dark vertical strokes of 4 px; and top edge
    s=(a[int(round(b))-4:int(round(b))-1,int(l):int(r)+1].sum(2)<150).all(0); xs=np.where(s)[0]+int(l); g=[]
    for x in xs: (g[-1].append(x) if g and x-g[-1][-1]<2 else g.append([x]))
    gx=[np.mean(v) for v in g if len(v)<=3]
    s=(a[int(t):int(b)+1,int(round(l))+2:int(round(l))+5].sum(2)<150).all(1); ys=np.where(s)[0]+int(t); g=[]
    for y in ys: (g[-1].append(y) if g and y-g[-1][-1]<2 else g.append([y]))
    return gx,[np.mean(v) for v in g if len(v)<=3]
out=[]
for j,(p,i,nm,(m0,xr,yt,yb)) in enumerate(AX):
    a=page(p); l,r,t,b=frame(a,i); gx,gy=ticks(a,l,r,t,b)
    # expected x tick pixels from the typed axis (500 d steps)
    ex=l+np.arange(0,xr+1,500)/xr*(r-l); dx=[min(abs(np.array(gx)-e)) if gx else 99 for e in ex[1:-1]]
    s=a[int(t)+2:int(b)-1,int(l)+2:int(r)-1]; R,G,B=s[...,0],s[...,1],s[...,2]; red=((R-np.maximum(G,B))>70)&(R>130)
    yy,xx=np.where(red); T=m0+(xx+int(l)+2-l)/(r-l)*xr; M=yt+(yy+int(t)+2-t)/(b-t)*(yb-yt); w=(R-np.maximum(G,B))[red]/255.; h=2.2/(b-t)*abs(yb-yt)   # ridge width about 2 px
    P0=float(E[j]['P']); best=None
    def score(q): return -(w*np.exp(-.5*((M-(q[0]-q[1]*np.cos(2*np.pi*(T-T.mean())/q[3]-q[2])))/h)**2)).sum()
    med=np.median(M); amp=(np.percentile(M,95)-np.percentile(M,5))/2
    # coarse grid with a wide ridge, then a fine simplex
    h0=h; h=4*h0; c=[]
    for P in P0*np.linspace(.82,1.35,28):
        for ph in np.arange(0,2*np.pi,np.pi/8):
            for A in (.8*amp,1.05*amp): q=[med,A,ph,P]; c.append((score(q),q))
    c.sort(key=lambda z:z[0])
    for sc,q in c[:4]:
        h=3*h0; r1=minimize(score,q,method='Nelder-Mead',options=dict(initial_simplex=np.array([q]+[[q[0]+.02*(k==0),q[1]*(1+.1*(k==1)),q[2]+.15*(k==2),q[3]*(1+.03*(k==3))] for k in range(4)]),maxiter=600,xatol=1e-4,fatol=1e-3)); h=h0
        r2=minimize(score,r1.x,method='Nelder-Mead',options=dict(maxiter=800,xatol=1e-5,fatol=1e-4))
        if best is None or r2.fun<best[0]: best=(r2.fun,r2.x)
    q=best[1]; 
    if q[1]<0: q=np.array([q[0],-q[1],q[2]+np.pi,q[3]])
    P=q[3]; tm=T.mean()+q[2]/(2*np.pi)*P; mid=(T.min()+T.max())/2; tm+=round((mid-tm)/P)*P
    e=E[j]; d=lambda x: (((x-tm)/P-(x-float(e['tmax_d']))/float(e['P_drawn']))+.5)%1-.5
    out.append(dict(n=j+1,name=e['name'],P=P,tmax=tm,A=q[1],m0=q[0],d_mid=d(mid),d_2017=d(57800.),d_2022=d(59900.),Prat=P/float(e['P_drawn']),Arat=q[1]/float(e['A_d']),nx=len(gx),dx=max(dx) if dx else 0,ptab=P0,frac=-best[0]/w.sum()))
w_=csv.DictWriter(open('check2/out/ref_ephem.csv','w'),out[0].keys()); w_.writeheader(); w_.writerows(out)
f=lambda k: np.array([o[k] for o in out]); rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
print('panels',len(out)); 
for k in('d_mid','d_2017','d_2022'): print(k,'median %.4f rsd %.4f max %.3f n>0.05: %d n>0.1: %d'%(np.median(f(k)),rs(f(k)),abs(f(k)).max(),(abs(f(k))>.05).sum(),(abs(f(k))>.1).sum()))
print('P ratio rsd %.4f max dev %.3f | A ratio med %.3f rsd %.3f | tick mismatch max px %.2f, panels > 1.5 px: %s'%(rs(f('Prat')),abs(f('Prat')-1).max(),np.median(f('Arat')),rs(f('Arat')),f('dx').max(),[(o['n'],round(o['dx'],1)) for o in out if o['dx']>1.5][:20]))
print('worst',[(o['n'],round(o['d_2022'],3),round(o['Prat'],3),round(o['frac'],2)) for o in sorted(out,key=lambda o:-abs(o['d_2022']))[:12]])
print('drawn period / table period -1: >3%%: %d, >10%%: %d'%((abs(f('P')/f('ptab')-1)>.03).sum(),(abs(f('P')/f('ptab')-1)>.1).sum()))
# contact sheets of axis labels
W=460; rowsN=19; sh=[]
for s0 in range(0,111,57):
    C=Image.new('RGB',(3*W,rowsN*58),'white'); D=ImageDraw.Draw(C)
    for k,(p,i,nm,ax) in enumerate(AX[s0:s0+57]):
        a=page(p); l,r,t,b=frame(a,i); q=Image.fromarray(a.astype('uint8')).crop((int(l)-25,int(b)+3,int(r)+25,int(b)+38)); x,y=(k//rowsN)*W,(k%rowsN)*58; C.paste(q,(x,y)); D.text((x+4,y+38),f'#{s0+k+1} {nm[:22]} typed {ax[0]:.0f}+{ax[1]:.0f}',fill='red')
    C.save(f'check2/out/xaxis{s0//57}.png')
C=Image.new('RGB',(16*84,7*180),'white'); D=ImageDraw.Draw(C)
for k,(p,i,nm,ax) in enumerate(AX):
    a=page(p); l,r,t,b=frame(a,i); q=Image.fromarray(a.astype('uint8')).crop((int(l)-42,int(t)-8,int(l)+6,int(b)+8)); x,y=(k%16)*84,(k//16)*180; C.paste(q,(x,y+18)); D.text((x+2,y+4),f'{k+1}: {ax[2]:g} {ax[3]:g}',fill='red')
C.save('check2/out/yaxis.png')
