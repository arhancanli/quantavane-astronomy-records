"""Read the published sine curves (red dots) and the points (black CRTS, blue LINEAR) of Graham+2015 figure 8 out of the picture files."""
import numpy as np, csv, json, re
from PIL import Image
from scipy.optimize import least_squares
from scipy import ndimage as nd
G=[]
for l in open('data/graham15.tsv'):
    f=l.rstrip('\n').split('\t')
    if len(f)>10 and f[0].strip().isdigit(): G.append(dict(n=int(f[0]),name=f[1].strip(),ra=f[2],dec=f[3],z=f[4],V=float(f[5]),P=float(f[6])))
pan=[]
for l in open('code/bhp_axes.txt'):
    w=l.strip().split('|')
    for k in range(1,len(w),2): pan.append((w[0],(k-1)//2,w[1+k-1] if 0 else w[k],[float(x) for x in w[k+1].split(',')]))
assert len(pan)==111==len(G),(len(pan),len(G))
cache={}; out=[]; pts={}
def boxes(a):
    dk=(a[...,:3].sum(2)<60); h,w=dk.shape
    H=[y for y in range(h) if max((len(s) for s in ''.join('1' if v else '0' for v in dk[y]).split('0')),default=0)>300]
    ys=[]; 
    for y in H:
        if not ys or y-ys[-1][-1]>2: ys.append([y])
        else: ys[-1].append(y)
    ys=[np.mean(y) for y in ys]; res=[]
    for t,b in zip(ys[::2],ys[1::2]):
        seg=dk[int(t)+3:int(b)-2]; c=np.where(seg.mean(0)>.97)[0]; xs=[]
        for x in c:
            if not xs or x-xs[-1][-1]>2: xs.append([x])
            else: xs[-1].append(x)
        xs=[np.mean(x) for x in xs]
        for l,r in zip(xs[::2],xs[1::2]): res.append((l,r,t,b))
    return res
for (pg,k,nm,(m0,xr,yt,yb)),g in zip(pan,G):
    if pg not in cache: a=np.array(Image.open(f'data/g15fig/{pg}_0.png').convert('RGB')).astype(float); cache[pg]=(a,boxes(a))
    a,bx=cache[pg]; l,r,t,b=bx[k]; key=lambda s: re.sub(r'\W','',s).upper()[-8:]
    li,ri,ti,bi=int(round(l))+2,int(round(r))-1,int(round(t))+2,int(round(b))-1
    s=a[ti:bi,li:ri]; R,Gn,B=s[...,0],s[...,1],s[...,2]
    red=np.clip(R-np.maximum(Gn,B),0,None); red[(R<120)]=0; yy,xx=np.mgrid[0:s.shape[0],0:s.shape[1]]
    sel=red>60; x=xx[sel]+li; y=yy[sel]+ti; w=red[sel]/255
    T=m0+(x-l)/(r-l)*xr; M=yt+(y-t)/(b-t)*(yb-yt)
    def res(p,P=None):
        P=p[3] if P is None else P; return np.sqrt(w)*(M-(p[0]-p[1]*np.cos(2*np.pi*(T-p[2])/P)))
    best=None
    for ph in np.arange(0,1,.125):
        q=least_squares(res,[M.mean(),np.ptp(M)/2.2,T.mean()+ph*g['P']],args=(g['P'],),loss='soft_l1',f_scale=(yb-yt)*.01)
        if q.x[1]>0 and (best is None or q.cost<best.cost): best=q
    q2=least_squares(res,list(best.x)+[g['P']],loss='soft_l1',f_scale=(yb-yt)*.01); rm=np.sqrt(np.mean(res(best.x,g['P'])**2)/np.mean(w))
    rm2=np.sqrt(np.mean(res(q2.x)**2)/np.mean(w)); cv=np.linalg.pinv(q2.jac.T@q2.jac)*2*q2.cost/max(1,len(T)/6); tm2=q2.x[2]; tm2+=round(((T.min()+T.max())/2-tm2)/q2.x[3])*q2.x[3]; tm=best.x[2]; tmid=(T.min()+T.max())/2; tm+=round((tmid-tm)/g['P'])*g['P']
    # points: solid squares (erode 3x3), black or blue
    P=[]
    for col,mk in (('C',(s.max(2)<50)),('L',(B>200)&(R<60)&(Gn<60))):
        e=nd.binary_erosion(mk,np.ones((3,3))); e[:2]=e[-2:]=False
        for xc in np.unique(np.where(e)[1])[::1]:
            yc=np.where(e[:,xc])[0]; lab=np.split(yc,np.where(np.diff(yc)>1)[0]+1)
            for q in lab: P.append((m0+(xc+li-l)/(r-l)*xr, yt+(q.mean()+ti-t)/(b-t)*(yb-yt),len(q),col))
    pts[g['n']]=P
    out.append(dict(n=g['n'],name=g['name'],panel=pg+'/'+str(k),label=nm,match=int(re.sub(r'\W','',nm).upper()[:9] in re.sub(r'\W','',g['name']).upper()),P=g['P'],P_drawn=round(q2.x[3],1),m0=round(best.x[0],4),A=round(best.x[1],4),tmax=round(tm,1),rms_mmag=round(1e3*rm,1),A_d=round(q2.x[1],4),tmax_d=round(tm2,1),rms_d=round(1e3*rm2,1),eP_d=round(cv[3,3]**.5,1),et_d=round(cv[2,2]**.5,1),px_day=round(xr/(r-l),2),px_mmag=round(1e3*(yb-yt)/(b-t),1),t0=round(T.min(),0),t1=round(T.max(),0),npt=len(P),lin=int(any(p[3]=='L' for p in P))))
w=csv.DictWriter(open('data/ephem.csv','w'),out[0].keys()); w.writeheader(); w.writerows(out); json.dump(pts,open('data/oldpts.json','w'))
A=np.array([o['A'] for o in out]); d=np.array([o['P_drawn']/o['P']-1 for o in out])
print('panels',len(out),'A median %.3f range %.3f %.3f'%(np.median(A),A.min(),A.max()),'P drawn/table-1: median %.4f, 16-84 %.4f %.4f, |.|>0.03: %d'%(np.median(d),*np.percentile(d,[16,84]),(abs(d)>.03).sum()),'rms mmag med',np.median([o['rms_mmag'] for o in out]))
for o in out:
    if abs(o['P_drawn']/o['P']-1)>.03 or not o['match']: print(o['n'],o['name'],'|',o['label'],o['P'],o['P_drawn'],o['A'],o['rms_mmag'])
