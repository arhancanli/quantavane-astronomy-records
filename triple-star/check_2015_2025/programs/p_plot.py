from r2phot import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as p, re
Z=np.load('M_star.npz'); S=frames('star',Z['M']); V=visits(S,Z['M']); T=V['t']; bad=(np.abs(T-2473.555)<.01)&(V['cb']=='bjg'); d=pars(np.load('top_1.npz')['X'][0]); H=.193; Tc=4103.6-.134; P=77.6132
u=lambda t:(t+H*np.sin(2*np.pi*(t-TI)/PI)-Tc+P/2)%P-P/2
y=(V['y']-1.07*V['o']); 
for c in np.unique(V['cb']): j=(V['cb']==c); y[j]-=np.average(y[j&V['quiet']],weights=1/V['e'][j&V['quiet']]**2)
x=u(T); k=(np.abs(x)<1.3)&(np.abs(inph(T))>.115)&(V['n']>1)&~bad; f,a=p.subplots(1,3,figsize=(13,4.1)); a[0].errorbar(x[k]*24,y[k]*100,V['e'][k]*100,fmt='o',ms=3,color='.72',ecolor='.87',lw=.7,label='ASAS-SN, single visits 2014-2026')
b=np.arange(-1.3,1.31,.2); m=[];xs=[];er=[]
for lo,hi in zip(b[:-1],b[1:]):
    j=k&(x>=lo)&(x<hi); w=1/V['e'][j]**2
    if j.sum()>1: xs.append((x[j]*w).sum()/w.sum()*24); m.append((y[j]*w).sum()/w.sum()*100); er.append(1.1*w.sum()**-.5*100)
a[0].errorbar(xs,m,er,fmt='ko',ms=5,lw=1.4,label='ASAS-SN, means of 5 hours'); W=np.load('wise/w.npz'); q=np.abs(W['t']-455.47)<1.3; a[0].errorbar(u(W['t'][q])*24,W['w1'][q]*100,1.75,fmt='s',ms=3.5,color='tab:blue',ecolor='#b9d3ea',lw=.7,label='NEOWISE (3.4 micron), 7-9 March 2016')
g=np.arange(4103.0,4104.5,.01); F=dips(d,g); ug=u(g); o=np.argsort(ug); a[0].plot(ug[o]*24,F[o]*100,'r-',lw=1.8,label='published model (TESS and Gaia only)'); a[0].set_xlim(-31,31); a[0].set_ylim(-7.5,8.5); a[0].set_xlabel('hours from the middle of the passage\n(motion of the pair taken out)'); a[0].set_ylabel('change of light (per cent)'); a[0].legend(fontsize=6.7,loc='upper center',ncol=1,framealpha=1); a[0].axhline(0,c='.8',lw=.6,zorder=0)
s=np.load('final.npz'); a[1].hist(s['z'],np.arange(-4,8,.35),color='.65'); a[1].axvline(float(s['true']),color='r',lw=2); a[1].set_xlabel('strength of the dips in ASAS-SN (standard errors)\ngrey: %d wrong clocks, red: the published clock'%len(s['z'])); a[1].set_ylabel('number of clocks')
H=s['H']; o=np.argsort(H[:,1]); a[2].plot(H[o,1],H[o,2],'k-o',ms=4); a[2].axvline(6.42,color='r',lw=2); a[2].text(6.9,.6,'published: 06:25 UTC',color='r',fontsize=8); a[2].text(14.6,6.5,'evenly spaced dips',fontsize=8); a[2].set_xlabel('hour of 8 January 2027 (UTC) for the middle of the dip\nif the pair swings more, less or the other way'); a[2].set_ylabel('how much better than no dips (chi-square)'); f.tight_layout(); f.savefig('plot_public.png',dpi=140); print('bins',np.round(xs,1),np.round(m,2),np.round(er,2))
