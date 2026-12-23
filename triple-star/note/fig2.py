import sys,os,datetime as dt; os.chdir('.'); sys.path.insert(0,'code'); sys.path.insert(0,'note'); import numpy as np, joint as J, tilt as T
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams.update({'font.size':8,'font.family':'serif'})
s0=open('note/fig.py').read(); exec(s0[s0.index('def utc(b):'):s0.index('for b0 in')])
rng=np.random.default_rng(6); PR={}; allr={4413.766:[],4491.688:[]}
for f in ('1','1cut','1ld','1lin'):
    C=np.load(f'data/chain_{f}.npz')['C']; X=C[len(C)//3:].reshape(-1,15); chi=np.array([(((np.abs(T.evolve(d:=J.setup(q),T.EP,d['cin'],d['dOm'])[0][:,0])-T.CI)/T.SI)**2).sum() for q in X]); w=np.exp(-.5*(chi-chi.min())); w/=w.sum(); PR[f]=X[rng.choice(len(X),200,p=w)]
Z=np.load('data/chain_1.npz'); b=Z['C'].reshape(-1,15)[Z['L'].ravel().argmax()]; d0=J.setup(b)
fig,ax=plt.subplots(2,3,figsize=(7.1,4.3))
for a,s,t0,tt in zip(ax[0],(65,101,38),(3094.65,4103.644,2355.24),('30 May 2023: in front','4 March 2026: in front','20 May 2021: behind')):
    t_,F,E=J.EV[s]; a.errorbar((t_-t0)*24,100*F,100*E,fmt='.',c='.45',ms=2.5,lw=.5); t=np.arange(t_.min(),t_.max(),.003); a.plot((t-t0)*24,100*J.flux(d0,t,1),c='#c0392b',lw=1.3); a.set_title(tt,fontsize=8); a.set_xlabel('hours from deepest point')
ax[0,0].set_ylabel('light of the extra dip (%)'); d=d0; P=d['P']; Ko=2*np.pi*d['aAB']*J.RS/86400/P/np.sqrt(1-d['ec']**2); out=lambda t:(lambda n:Ko*(np.cos(n+d['om'])+d['ec']*np.cos(d['om'])))(J.nu_of(t,P,d['T'],d['ec'],d['om'])[0]); tg=np.linspace(0,1,200)
a=ax[1,0]; r=J.rv-d['gam']+d['K1']*np.sin(2*np.pi*(J.tv-J.Ti)/J.Pi); a.errorbar(((J.tv-d['T'])/P)%1,r,J.ev,fmt='.',c='.35',ms=3,lw=.6); a.plot(tg,out(d['T']+tg*P),c='#c0392b',lw=1.3); a.set_xlabel('phase of the 77.6-day orbit'); a.set_ylabel('speed (km/s)'); a.set_title('Gaia speeds, long orbit',fontsize=8)
for a,t0,tt in ((ax[1,1],4413.766,'PREDICTED: 8 January 2027'),(ax[1,2],4491.688,'PREDICTED: 27 March 2027')):
    t=np.arange(t0-.5,t0+.5,.004)
    for (f,X),c in zip(PR.items(),('#c0392b','#2471a3','#1e8449','#b9770e')):
        F=[]
        for q in X: d=J.setup(q); (cc,om),=T.evolve(d,t0,d['cin'],d['dOm'])[0]; y=J.flux(dict(d,cin=cc,dOm=om),t,1); F.append(y); k=np.nonzero(y<-.0003)[0]; allr[t0].append((t[y.argmin()],-100*y.min(),t[k[0]],t[k[-1]]))
        q=100*np.percentile(F,[16,50,84],0); a.fill_between((t-t0)*24,q[0],q[2],color=c,alpha=.15,lw=0); a.plot((t-t0)*24,q[1],c=c,lw=1)
    a.set_title(tt,fontsize=8); a.set_xlabel('hours from the time in Table 2'); a.set_ylim(-3.4,.3)
fig.tight_layout(); fig.savefig('note/fig.pdf'); fig.savefig('note/fig.png',dpi=170)
for t0,L in allr.items():
    L=np.array(L); m=np.median(L,0); s=L.std(0); print(t0,'min %.3f+-%.3f depth %.2f (%.2f-%.2f) start %.3f+-%.3f end %.3f+-%.3f'%(m[0],s[0],m[1],*np.percentile(L[:,1],[2.5,97.5]),m[2],s[2],m[3],s[3]),'| UTC',[utc(x)[0].strftime('%d %b %H:%M') for x in (m[0],m[2],m[3])])
print('other tilt sign (referee1): ',utc(4413.737)[0],utc(4491.692)[0],'opposite rotation',utc(4414.156)[0])
