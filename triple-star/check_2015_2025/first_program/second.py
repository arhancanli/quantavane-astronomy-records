"""second program: uses no three-star model and no code of the first. Clock from the two TESS dips only (P 77.613, middle of the two), box windows, visits, medians per camera and season; the ordinary eclipses are cut out, not modelled."""
import csv,os,numpy as np
O=os.path.expanduser('DATA/')
def visits(f,cut=True):
    a=[]
    for r in csv.reader(l for l in open(O+f) if not l.startswith('#')):
        if r[0]=='bjd': H=r; continue
        d=dict(zip(H,r))
        if d['flux'] and d['flux_err']: a.append((float(d['bjd']),float(d['flux']),d['camera']+d['band']))
    t=np.array([x[0] for x in a]); t=np.where(t>2.4e6,t-2457000,t); x=np.array([x[1] for x in a]); c=np.array([x[2] for x in a]); yr=np.floor((t-150)/365.25).astype(int)
    p=(t-3069.8119)/2.324567; p=(p-np.round(p))*2.324567; ok=np.abs(p)>.115 if cut else np.ones(len(t),bool); y=np.full(len(t),np.nan); e=np.full(len(t),np.nan)
    for q in set(zip(c,yr)):
        j=(c==q[0])&(yr==q[1]); 
        if (j&ok).sum()<15: continue
        m=np.median(x[j&ok]); y[j]=x[j]/m-1; e[j]=1.4826*np.median(np.abs(y[j&ok]))
    k=ok&np.isfinite(y)&(np.abs(y)<6*e); t,y,e=t[k],y[k],e[k]; n=np.round(t*5).astype(int); V=[]
    for q in np.unique(n): j=n==q; V.append((t[j].mean(),np.median(y[j]),(1.2 if j.sum()>1 else 1)*np.median(e[j])/j.sum()**.5))
    return np.array(V)
def box(V,P,T,h=.16):
    u=(V[:,0]-T+P/2)%P-P/2; i=np.abs(u)<h; w=1/V[:,2]**2
    if i.sum()<3: return 0,9,0
    m=(V[i,1]*w[i]).sum()/w[i].sum(); b=(V[~i,1]*w[~i]).sum()/w[~i].sum(); return m-b,(1/w[i].sum())**.5,i.sum()
T0=(3094.650+4103.644-13*77.613)/2; T0=4103.6; P0=(4103.644-3094.650)/13
print('period from the two TESS dips alone %.4f'%P0)
for f in ('star','comp0','comp1','comp2','comp3'):
    V=visits(f+'.csv'); d,e,n=box(V,77.613,4103.55); a=np.array([box(V,77.613,4103.55+s) for s in np.arange(1,76.6,.32)]); z=a[:,0]/a[:,1]; W=V[np.abs(V[:,0]-3094.6)>2]; W=W[np.abs(W[:,0]-4103.6)>2]; d2,e2,n2=box(W,77.613,4103.55)
    print('%-6s visits %d | depth in the window %.4f+-%.4f (%.1f sigma, %d visits) | %d other phases: mean %.2f sd %.2f deepest %.2f, as deep %d | without the TESS nights %.4f+-%.4f n %d'%(f,len(V),d,e,d/e,n,len(z),z.mean(),z.std(),z.min(),(z<=d/e).sum(),d2,e2,n2))
V=visits('star.csv'); PP=np.arange(60,100,.004); Z=np.array([(lambda q:q[0]/q[1])(box(V,p,4103.55)) for p in PP]); o=np.argsort(Z)[:12]; print('scan 60 to 100 d, clock fixed at the 2024 dip: deepest',[(round(PP[i],3),round(Z[i],1)) for i in o]); 
for m in (1,2,3,6,13): d,e,n=box(V,1008.994/m,4103.55); print('alias %.1f d: depth %.4f+-%.4f n %d'%(1008.994/m,d,e,n))
