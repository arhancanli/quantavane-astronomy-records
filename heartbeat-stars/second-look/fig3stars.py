import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from common3 import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
X=json.load(open(W+'three3.json')); I={o['tic']:i for i,o in D.items()}
print('longest possible eclipse at periastron (R2 = R1 taken, impact 0) against the measured dip:')
for tic in X:
    c=C[I[tic]]; P,e,w=float(c['period_d']),float(c['ecc']),np.radians(float(c['omega_gaia_deg'])); M,R1=float(c['M1_msun']),float(c['R1_rsun']); m2=D[I[tic]]['m2']; a=215.03*((M+m2)*(P/365.25)**2)**(1/3); r_a=(1-e*e)/(1+e*abs(np.sin(w))); dur=P/np.pi*(2*R1/a)*np.sqrt(1-e*e)/(1+e*abs(np.sin(w))); print(tic,c['no'],'R1 %.2f M1 %.2f m2 %.2f a %.1f Rsun'%(R1,M,m2,a),'longest eclipse %.2f d'%dur,'dip width at a quarter of its depth',X[tic]['dip']['width_days'],'d; dip-only model needs full width %.2f d'%(2*X[tic]['models']['dip_in_nontide'][1]*P))
fig,ax=plt.subplots(3,2,figsize=(13,12))
for row,tic in zip(ax,X):
    i=I[tic]; r=R[i]; v=S.verdict(r); t,y,sec=curve(i,v['nm']); F=T.Fit(t,y,sec,r['e'],r['w']); f,co,x,mod,res=F.f(v['P'],v['T0'],True); cy=np.floor((t-v['T0'])/v['P']+.5); ph=(t-v['T0'])/v['P']-cy; k=0; cut=np.r_[0,np.nonzero((np.diff(t)>.6)|(np.diff(sec)!=0))[0]+1,len(t)]
    step=np.ptp(np.array(F.B).T@co)*1e3*.9
    for u in np.unique(cy):
        g=(cy==u)&(np.abs(ph)<.22)
        if g.sum()<30 or k>9: continue
        for a,b in zip(cut[:-1],cut[1:]):
            q=np.arange(a,b); q=q[g[a:b]]
            if len(q)>4: p=np.polyfit(t[a:b]-t[a],y[a:b],1) if t[b-1]-t[a]>3 else [0,np.median(y[a:b])]; row[0].plot(ph[q],(y[q]-np.polyval(p,t[q]-t[a]))*1e3-k*step,'.-',ms=3,lw=.6)
        row[0].text(.225,-k*step,f'S{sec[g][0]}',fontsize=7); k+=1
    row[0].axvline(0,c='b',lw=.5,ls=':'); row[0].set_title(f'{C[i]["no"]} TIC {tic} P={v["P"]:.3f} e={r["e"]:.2f}: raw passages, straight line taken out (ppt)',fontsize=9)
    m=(mod-np.median(mod))*1e3; o=np.argsort(x); row[1].plot(x,m+res*1e3,'.',c='.7',ms=2); b=np.linspace(-.5,.5,121); d=np.digitize(x,b)-1; row[1].plot((b[:-1]+b[1:])/2,[np.median((m+res*1e3)[d==j]) if (d==j).sum()>1 else np.nan for j in range(120)],'k.',ms=5); row[1].plot(x[o],m[o],'r-',lw=1); row[1].set_xlim(-.5,.5); row[1].set_title('all points, polynomials out; red: tide model',fontsize=9)
plt.tight_layout(); plt.savefig(W+'fig3stars.png',dpi=72)
print('RESULT fig3stars')
