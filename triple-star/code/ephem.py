import sys; sys.path.insert(0,'code')
import numpy as np, json; from common import *; from scipy.optimize import least_squares,curve_fit
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
X=[(3094.65,.45),(4103.66,.45)]
D={}; P0,T0=2.32454,3069.84
# eclipse times by trapezoid + ellipsoidal harmonic model per sector; 2 passes
def trap(p,d,w,i):  # phase distance in days, depth, full half-width, ingress
    x=np.abs(p); return -d*np.clip((w-x)/max(i,1e-3),0,1)
def ph(t,P,T): return (t-T+P/2)%P-P/2
all_t=[];all_f=[];all_s=[]
for s in SECS:
    o=load('421256472',s); t,f=o['t'],o['f']; bad=np.zeros(len(t),bool)
    for x,w in X: bad|=np.abs(t-x)<w
    if s==93: bad|=(t<3830.6)|((t>3842.5)&(t<3844))|(t>3855.2)
    if s==101: bad|=(t>4112.4)&(t<4114.6)|(t>4125.2)|(t<4101)
    if s==38: pass
    m=bad|(np.abs(ph(t,P0,T0+ (0)))<.0)
    D[s]=(t,f,bad)
def fit_sector(s,P,T,shape):
    t,f,bad=D[s]; 
    return
# global iterative: ephemeris from per-event fits
def template(p,th): d,w,i,a,b,c,e,d2=th; return trap(p,d,w,i)+a*np.cos(4*np.pi*p/PP)+b*np.cos(2*np.pi*p/PP)+c*np.sin(2*np.pi*p/PP)+e*np.sin(4*np.pi*p/PP)+trap(np.abs(p)-PP/2,d2,w,i)
PP,TT=P0,T0; th=np.array([.02,.17,.06,-.002,0,0,0,.0])
for it in range(4):
    T1=[];F1=[];S1=[]
    for s in SECS:
        t,f,bad=D[s]; r=f-template(ph(t,PP,TT),th); tr=detrend(t,r,bad); y=f-tr+1; g=~bad&np.isfinite(y); T1.append(t[g]);F1.append(y[g]);S1.append(np.full(g.sum(),s))
    tt=np.concatenate(T1);ff=np.concatenate(F1);ss=np.concatenate(S1); sg={s:1.4826*np.median(np.abs(np.diff(ff[ss==s])))/1.414 for s in SECS}; e=np.array([sg[s] for s in ss])
    # bin 10 min
    B=[binit(tt[ss==s],ff[ss==s],10/1440)[:4]+(s,) for s in SECS]; bt=np.concatenate([b[0] for b in B]); bf=np.concatenate([b[1] for b in B]); be=np.concatenate([sg[b[4]]/np.sqrt(b[3]) for b in B]); be=np.hypot(be,.0008)
    def res(q):
        global PP; PP=q[1]; return (bf-1-q[2]-template(ph(bt,q[1],q[0]),q[3:]))/be
    if it==0:
        g0=[(np.sum(res(np.r_[a,p,0,th])**2),a,p) for p in np.linspace(2.32440,2.32470,31) for a in 3069.80+np.linspace(-.12,.12,25)]; g0=min(g0); print('grid',g0); TT,PP=g0[1:]
    r=least_squares(res,np.r_[TT,PP,0,th],x_scale=np.r_[.01,1e-5,.001,.002,.01,.01,.001,.001,.001,.001,.001],loss='soft_l1',bounds=(np.r_[TT-.2,PP-1e-3,-.02,.005,.08,.005,-.02,-.02,-.02,-.02,-.01],np.r_[TT+.2,PP+1e-3,.02,.05,.3,.15,.02,.02,.02,.02,.02])); TT,PP=r.x[:2]; th=r.x[3:]
    J=np.linalg.pinv(r.jac.T@r.jac); er=np.sqrt(np.diag(J))
print('P',PP,er[1],'T0',TT,er[0],'shape d,w,i,a,b,c,e,d2',np.round(th,5),'err',np.round(er[3:],5),'chi2',2*r.cost/len(bt),len(bt))
json.dump(dict(P=PP,eP=er[1],T0=TT,eT0=er[0],th=list(th),eth=list(er[3:])),open('data/inner_421.json','w'))
# individual event times
ev=[]
for s in SECS:
    t,f,bad=D[s]; tr=detrend(t,f-template(ph(t,PP,TT),th),bad); y=f-tr-1
    for n in range(int(np.floor((t[0]-TT)/PP)),int(np.ceil((t[-1]-TT)/PP))+1):
        c=TT+n*PP; g=(np.abs(t-c)<.45)&~bad&np.isfinite(y)
        cad=np.median(np.diff(t)); 
        if g.sum()*cad<.6: continue
        def m(x,dt,d,z,sl): q=th.copy(); q[0]=d; return template(ph(x,PP,TT+dt),q)+z+sl*(x-c)
        try: po,co=curve_fit(m,t[g],y[g],[0,th[0],0,0],sigma=np.full(g.sum(),sg[s]),absolute_sigma=True)
        except Exception: continue
        rr=y[g]-m(t[g],*po); ch=np.sum((rr/sg[s])**2)/(g.sum()-4); ev.append((s,n,c,po[0],np.sqrt(co[0,0]*max(1,ch)),po[1],np.sqrt(co[1,1]*max(1,ch))))
ev=np.array(ev); np.savetxt('data/inner_times_421.csv',ev,delimiter=',',header='sector,n,tcalc,OC_d,err_d,depth,edepth',comments='',fmt='%.6f')
print('events',len(ev),'median err s',np.median(ev[:,4])*86400,'rms OC s',np.std(ev[:,3])*86400)
for s in SECS:
    k=ev[:,0]==s; w=1/ev[k,4]**2; print(s,k.sum(),'mean OC %.0f +- %.0f s'%(86400*np.sum(w*ev[k,3])/w.sum(),86400/np.sqrt(w.sum())),'depth %.4f +- %.4f'%(np.average(ev[k,5],weights=1/ev[k,6]**2),1/np.sqrt(np.sum(1/ev[k,6]**2))))
o=ev[:,1]%2==0
for nm,k in (('even',o),('odd',~o)): w=1/ev[k,6]**2; print(nm,'depth %.5f +- %.5f'%(np.average(ev[k,5],weights=w),1/np.sqrt(w.sum())))
# plots: fold, zoom of extra dips
fig,ax=plt.subplots(2,2,figsize=(15,10)); p=ph(bt,PP,TT); ax[0,0].plot(p,bf,'.',ms=2,c='.7'); q=np.linspace(-PP/2,PP/2,150); k=np.digitize(p,q); ax[0,0].plot([p[k==i].mean() for i in range(1,150) if (k==i).any()],[np.median(bf[k==i]) for i in range(1,150) if (k==i).any()],'ro',ms=3); z=np.linspace(-PP/2,PP/2,900); ax[0,0].plot(z,1+r.x[2]+template(z,th),'b-'); ax[0,0].set_ylim(.97,1.01); ax[0,0].set_title('fold at P=%.6f'%PP)
a=ax[0,1]
for s in SECS: k=ev[:,0]==s; a.errorbar(ev[k,2],ev[k,3]*1440,ev[k,4]*1440,fmt='.',label=str(s))
a.set_ylabel('O-C min'); a.set_title('inner eclipse times'); a.legend(fontsize=7)
for a,(x,w),s in ((ax[1,0],X[0],65),(ax[1,1],X[1],101)):
    t,f,bad=D[s]; g=np.abs(t-x)<2.2; tr=detrend(t,f-template(ph(t,PP,TT),th),bad); T,F,E,N=binit(t[g],f[g],15/1440); a.errorbar(T,F,E,fmt='k.',ms=3,lw=.6); a.plot(t[g],(tr+template(ph(t,PP,TT),th))[g],'b-',lw=.8); y=(f-template(ph(t,PP,TT),th)-tr); T,F,E,N=binit(t[g],y[g],15/1440); a.errorbar(T,F+.985-.02,E,fmt='r.',ms=3,lw=.6); a.axhline(.965,c='r',lw=.4); a.set_xticks(np.arange(np.ceil((x-2.2)*2)/2,x+2.2,.5)); a.grid(alpha=.3); a.set_title(f'S{s}: black = raw QLP aperture, blue = inner pair model + trend, red = residual (shifted)')
plt.tight_layout(); plt.savefig('plots/fold_zoom_421.png',dpi=70)
