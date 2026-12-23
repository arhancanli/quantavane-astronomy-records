import json,numpy as np,sys; sys.path.insert(0,'code'); from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
I=json.load(open('data/inner_421.json')); P,T0,th=I['P'],I['T0'],np.array(I['th'])
def trap(p,d,w,i): return -d*np.clip((w-np.abs(p))/max(i,1e-3),0,1)
def tem(p): d,w,i,a,b,c,e,d2=th; return trap(p,d,w,i)+a*np.cos(4*np.pi*p/P)+b*np.cos(2*np.pi*p/P)+c*np.sin(2*np.pi*p/P)+e*np.sin(4*np.pi*p/P)+trap(np.abs(p)-P/2,d2,w,i)
ph=lambda t:(t-T0+P/2)%P-P/2
fig,ax=plt.subplots(8,1,figsize=(16,15)); L=[]
for a,s in zip(ax,SECS):
    o=load('421256472',s); t,f=o['t'],o['f']; m=np.zeros(len(t),bool)
    for x in (3094.65,4103.66): m|=np.abs(t-x)<.4
    r=f-tem(ph(t)); 
    # wide median filter 1.5 d, dips masked
    T,F,E,N=binit(t[~m],r[~m],.02); q=np.array([np.median(F[np.abs(T-x)<.75]) if (np.abs(T-x)<.75).sum()>10 else np.nan for x in np.arange(t[0],t[-1],.05)]); y=r-np.interp(t,np.arange(t[0],t[-1],.05),q)
    T,F,E,N=binit(t,y,1/24); a.plot(T,F*100,'k.-',ms=3,lw=.4); a.set_ylim(-3.2,.8); a.set_ylabel(f'S{s} %'); a.grid(alpha=.3); a.set_xticks(np.arange(np.ceil(t[0]),t[-1],1)); a.tick_params(labelsize=7)
    for x in np.arange(t[0]+.2,t[-1]-.2,.05):
        k=np.abs(t-x)<.12; k2=(np.abs(t-x)>.35)&(np.abs(t-x)<.8)
        if k.sum()*np.median(np.diff(t))>.18 and k2.sum()*np.median(np.diff(t))>.4: L.append((np.mean(y[k])-np.median(y[k2]),x,s))
plt.tight_layout(); plt.savefig('plots/resid_421.png',dpi=65); L=np.array(L); sd=1.4826*np.median(np.abs(L[:,0]-np.median(L[:,0]))); print('robust scatter of 0.24 d boxes %.5f'%sd); used=[]
for d,x,s in L[np.argsort(L[:,0])]:
    if all(abs(x-u)>.6 for u in used): used.append(x); print('%.3f S%d depth %.4f = %.1f sigma, inner phase %.2f'%(x,s,-d,-d/sd,((x-T0)/P)%1))
    if len(used)>9: break
