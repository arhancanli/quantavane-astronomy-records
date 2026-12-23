"""check2: the frozen rule on the blind visits. Output verdict_lc.csv and one plot sheet by P number."""
import json,csv,numpy as np,hashlib,time
from scipy.optimize import brentq
S='scratch/c2b/'; H='collisions/check2/'; D=json.load(open(S+'blind_visits.json')); Z={1:309.54,2:171.787}; lam={1:3.353,2:4.603}
def ratio(T): x=14387.77/T; return (lam[1]/lam[2])**3*(np.exp(x/lam[1])-1)/(np.exp(x/lam[2])-1)
def temp(r):
    if not r>ratio(9000): return np.inf
    return brentq(lambda T: ratio(T)-r,120,9000) if r<ratio(120) else 0
def visits(V):
    o=[]
    for v in V:
        d=dict(t=v['t'],old=v['t']<2013); X=v['rows']
        for k in (1,2):
            a=np.array([[x[1],x[2],x[3*k],x[3*k+2]] for x in X if x[3*k] is not None],float)
            if len(a)>=4:
                m=np.median(a[:,2]); e=np.hypot(1.483*np.median(abs(a[:,2]-m))*1.25/np.sqrt(len(a)),.030 if d['old'] else .010); f=Z[k]*1e3*10**(-.4*m); s=lambda j: max(1.483*np.median(abs(a[:,j]-np.median(a[:,j]))),.05)/np.sqrt(len(a))*1.25
                d[k]=dict(m=m,e=e,f=f,ef=f*e*.921,x=np.median(a[:,0]),y=np.median(a[:,1]),ex=s(0),ey=s(1),n=len(a),flag=a[:,3].mean())
        if 2 in d: o.append(d)
    return o
W=lambda x,e: (np.sum(x/e**2)/np.sum(1/e**2),np.sum(1/e**2)**-.5)
def judge(V):
    v=visits(V); n=len(v)
    if n<8: return dict(cls='NO DATA',nv=n),v
    t=np.array([d['t'] for d in v]); g=lambda k,c: np.array([d[k][c] if k in d else np.nan for d in v]); f2,e2=g(2,'f'),g(2,'ef'); f1,e1=g(1,'f'),g(1,'ef'); best=None; tr=[]
    for c in range(3,n-1):
        q=np.median(f2[:c]); sd=max(np.std(f2[:c],ddof=1),np.median(e2[:c])); J=np.mean(f2[c:c+2])-q; ej=np.sqrt(sd**2*(1/c+0)+sd**2+np.mean(e2[c:c+2]**2)/2) ; 
        if J<=0 or -2.5*np.log10(q/(q+J))<.08: continue
        r2=np.std(f2[:c],ddof=1)<=.25*J and np.max(abs(f2[:c]-q))<=.5*J; p=np.polyfit(t[:c],f2[:c],1); r3=abs(p[0]*(t[c-1]-t[0]))<.4*J; s=J/ej; tr.append((s,c,r2,r3))
        if r2 and r3 and (best is None or s>best[0]): best=(s,c,q,J)
    chi=np.sqrt(np.nanmean((f2-np.median(f2))**2/e2**2)); amp=-2.5*np.log10(np.nanmin(f2)/np.nanmax(f2)); R=dict(nv=n,rms_sig=chi,ptp_w2=amp,w1=np.nanmedian(g(1,'m')),w2=np.nanmedian(g(2,'m')),flag=np.nanmean(g(2,'flag')))
    if best and best[0]>=7:
        s,c,q,J=best; q1=np.nanmedian(f1[:c]); post=slice(c,min(n,c+4)); g1=f1[post]-q1; g2=f2[post]-q; ok=np.isfinite(g1); E1=np.sqrt(e1[post]**2+(q1*.0092)**2+np.nanvar(f1[:c],ddof=1)/c); E2=np.sqrt(e2[post]**2+(q*.0092)**2+np.var(f2[:c],ddof=1)/c)
        a1,b1=W(g1[ok],E1[ok]); a2,b2=W(g2,E2); b1=np.hypot(b1,q1*.0092); b2=np.hypot(b2,q*.0092); rng=np.random.default_rng(1); rr=(a2+b2*rng.normal(size=4000))/np.maximum(a1+b1*rng.normal(size=4000),1e-9); lo,md,hi=np.percentile(rr,[16,50,84]); r4=a1/b1>-2; r5=lo>.62
        T=[temp(x) for x in (hi,md,lo)]; P=[]
        for k,f,q0 in ((1,f1,q1),(2,f2,q)):
            x,y,ex,ey=(g(k,z) for z in ('x','y','ex','ey')); pre=np.arange(c); pr=pre[np.isfinite(x[pre])&(t[pre]>2013)]; po=np.arange(c,min(n,c+4)); po=po[np.isfinite(x[po])]
            if len(pr)<3 or len(po)<1: continue
            for z,ez in ((x,ex),(y,ey)):
                x0=np.mean(z[pr]); s0=max(np.std(z[pr],ddof=1),np.median(ez[pr])); ff=np.mean(f[po]); x1=np.sum(z[po]*f[po])/np.sum(f[po]); dF=ff-q0; P.append((k,(ff*x1-q0*x0)/dF-x0,np.hypot(ff*s0/np.sqrt(len(po)),q0*s0/np.sqrt(len(pr)))/abs(dF),x0))
        ax=[p for i,p in enumerate(P) if i%2==0 and p[2]<3]; ay=[p for i,p in enumerate(P) if i%2==1 and p[2]<3]
        if ax and ay:
            ox,sx=W(np.array([p[1] for p in ax]),np.array([p[2] for p in ax])); oy,sy=W(np.array([p[1] for p in ay]),np.array([p[2] for p in ay])); off=np.hypot(ox,oy); so=np.hypot(ox*sx,oy*sy)/off if off>0 else sx; on=off<1 or off<3*so
        else: ox=oy=off=so=np.nan; on=False
        cl='VARIABLE' if not(r4 and r5) else 'RISE ON STAR' if on else 'RISE NEIGHBOUR'
        last=np.mean(f2[-3:])/q; R.update(cls=cl,sig=s,t_before=t[c-1],t_after=t[c],dW1=2.5*np.log10(np.nanmean(f1[c:c+2])/q1),dW2=2.5*np.log10((q+J)/q),peakW1=2.5*np.log10(np.nanmax(f1[c:])/q1),peakW2=2.5*np.log10(np.max(f2[c:])/q),t_peak=t[c+np.argmax(f2[c:])],lastW2=2.5*np.log10(last),T=T[1],T_lo=T[0],T_hi=T[2],r4=r4,r5=r5,dx=ox,dy=oy,off=off,eoff=so,ex1=a1,ex2=a2)
    else:
        R['cls']='VARIABLE' if chi>5 and amp>.05 else 'QUIET'
        if tr: s,c,r2,r3=max(tr); R.update(sig=s,t_after=t[c],why='best cut fails '+','.join(w for w,b in (('R1',s>=7),('R2',r2),('R3',r3)) if not b))
    return R,v
if __name__=='__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    C='cls sig t_before t_after dW1 dW2 peakW1 peakW2 t_peak lastW2 T T_lo T_hi dx dy off eoff r4 r5 nv rms_sig ptp_w2 w1 w2 flag why'.split(); fg,ax=plt.subplots(7,6,figsize=(24,22)); f=open(H+'verdict_lc.csv','w'); f.write('id,'+','.join(C)+'\n')
    for a,(p,V) in zip(ax.flat,sorted(D.items())):
        R,v=judge(V); f.write(p+','+','.join((f'{R[c]:.3f}' if isinstance(R.get(c),(float,np.floating)) else str(R.get(c,'')).replace(',','+')) for c in C)+'\n')
        for k,cc in ((1,'b'),(2,'r')):
            b=[d for d in v if k in d]
            if b: m0=np.median([d[k]['m'] for d in b[:4]]); a.errorbar([d['t'] for d in b],[d[k]['m']-m0 for d in b],[d[k]['e'] for d in b],fmt='o-',ms=3,lw=.6,color=cc)
        a.set_title(f"{p} {R['cls']} {R.get('sig',0):.0f}",fontsize=9); y=a.get_ylim(); a.set_ylim(max(y[1],.06),min(y[0],-.06)); print(p,R['cls'],'%.1f'%R.get('sig',0),'rms %.1f'%R.get('rms_sig',0),R.get('why',''),*(f'{c}={R[c]:.2f}' for c in 't_before t_after dW1 dW2 T off eoff'.split() if c in R and R['cls'].startswith('RISE')))
    f.close(); plt.tight_layout(); plt.savefig(S+'sheet.png',dpi=55); print('sha256 verdict_lc.csv',hashlib.sha256(open(H+'verdict_lc.csv','rb').read()).hexdigest(),time.ctime())
