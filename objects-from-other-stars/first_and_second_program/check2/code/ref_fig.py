import sys,numpy as np; from scipy.stats import poisson; from scipy.optimize import brentq
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B=sys.argv[1]; d=np.load(B+'/data/composite.npz'); H,C=d['Hs'],d['C']; e=np.load(B+'/data/exposure.npz'); POST,PRE=float(e['POST']),float(e['PRE']); Hz=np.arange(5,25,.02)+.01
def E(q,Y=C,Hm=5.,n=.1):
    a=(q-1)/5; y=np.log10(Y); L=np.interp(Hz,H,y); L=np.where(Hz<H[0],y[0]+(y[1]-y[0])/(H[1]-H[0])*(Hz-H[0]),L); k=Hz>=Hm; return float(np.sum((n*a*np.log(10)*10**(a*(Hz-22.25))*10**L*.02)[k]))
u=(np.arange(4000)+.5)/4000; from scipy.stats import norm; z=np.exp(.5*norm.ppf(u)); P=lambda x,k: np.mean(poisson.cdf(k,x*z)); lim=lambda ex,k: .1*brentq(lambda s:P(ex*s,k)-.05,1e-4,500)
D={2.5:514,2.8:244,3.:168,3.5:87.1,4.:58.6}; print('q | P none inert | P <=2 any | n95 inert | n95 any(<=2) | n95 with 1I counted (1 find, 2010.5 on) | Rubin ten years at these limits | Dorsey at 0.1')
for q,v in D.items():
    x=E(q); l0,l2,l1=lim(x,0),lim(x,2),lim(x*(POST+PRE)/POST,1); print(q,'%.2f | %.2g | %.2g | %.3f | %.3f | %.3f | %.1f %.1f %.1f | %.1f'%(x,P(x,0),P(x,2),l0,l2,l1,v*l0,v*l2,v*l1,v*.1), '| spread of P none over the six fits:',' '.join('%.2g'%np.exp(-E(q,d[k])) for k in d.files if k[:2]=='f_'))
g=np.linspace(2.5,4.5,41); p0=np.array([P(E(q),0) for q in g]); p2=np.array([P(E(q),2) for q in g]); print('q where chance of none = 0.05: %.2f; of two or fewer: %.2f'%(np.interp(.05,p0,g),np.interp(.05,p2,g)))
f,a=plt.subplots(1,2,figsize=(11,4.4)); f.patch.set_facecolor('white')
a[0].semilogy(g,p0,'b-',lw=2,label='no inert find since Oct 2017'); a[0].semilogy(g,p2,'g--',lw=2,label='two or fewer finds of any kind'); a[0].semilogy(g,[P(E(q,Hm=17.),0) for q in g],'b:',label='no inert find, if all above about 2 km are active'); a[0].semilogy(g,[P(E(q,Hm=19.),0) for q in g],'c:',label='no inert find, if all above about 0.8 km are active'); a[0].axhline(.05,color='k',lw=.8)
a[0].set_xlabel('slope q of the size law, dN/dD = D^-q'); a[0].set_ylabel('chance, survey error of a factor 1.65 folded in'); a[0].set_title('0.1 objects per cubic au with H < 22',fontsize=10); a[0].legend(fontsize=7.5,loc='lower right'); a[0].set_ylim(3e-4,1)
qs=np.array(list(D)); L=np.array([lim(E(q),0) for q in qs]); v=np.array(list(D.values())); a[1].semilogy(qs,v*.24,'kv--',ms=5,label='Dorsey et al. 2025, 0.24 per cubic au'); a[1].semilogy(qs,v*.1,'ks--',ms=5,label='Dorsey et al. 2025, 0.1 per cubic au'); a[1].errorbar(qs,v*L,yerr=[v*L*.35,0*L],uplims=True,fmt='bo',ms=6,label='95 percent limit from no inert find since 1I'); a[1].set_xlabel('slope q of the size law'); a[1].set_ylabel('inert objects Rubin finds in ten years'); a[1].legend(fontsize=8); a[1].set_ylim(3,200)
f.tight_layout(); f.savefig(B+'/best_figure.png',dpi=130)
