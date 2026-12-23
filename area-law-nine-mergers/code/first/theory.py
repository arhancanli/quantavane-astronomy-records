# how well can a ring of loudness rho tell "no growth" from relativity? noise flat over the tone's band, phase and amplitude free, times known
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from area import *
def ov(f1,t1,f2,t2): # match maximised over phase of two damped tones
    return 2*np.sqrt(1/t1/t2)/np.abs(1/t1+1/t2+2j*np.pi*(f1-f2))
def ft(A,x,M=1.): m=np.sqrt(A*2/(1+s1(x)))*M; w,t=kerr(np.atleast_1d(x)); return w/m/2/np.pi,t*m
X=np.linspace(0,.98,99)
for q,c in ((1.,0.),(.7,0.),(1.,.3)):
    q,c=np.array([q]),np.array([c]); mf,xf=final(q,c); a0=np.exp(lnA0(np.ones(1),q,c))[0]; y=float(np.log(np.exp(lnA(mf,xf))[0]/a0)); f0,t0=ft(np.exp(lnA(mf,xf))[0],xf[0]); print('mass ratio %.1f spins %.1f: relativity y %.3f, final spin %.2f'%(q[0],c[0],y,xf[0]))
    for A in (1.,.8,.5):
        m=ov(f0,t0,*ft(A*a0,X)); k=m.argmax(); s=np.sqrt(1-m**2); print('   area ratio %.1f: most similar ending has spin %.2f, match %.4f, seen at rho x %.3f sigma: 3 sigma needs ring loudness %.0f; with the spin of relativity: match %.3f, 3 sigma needs %.0f'%(A,X[k],m[k],s[k],3/s[k],np.interp(xf[0],X,m),3/np.sqrt(1-np.interp(xf[0],X,m)**2)))
R=[]
for n in N9: z=np.load(f'{RD}/data/on_{n}.npz'); r=(z['snrX']**2).sum(1); R.append(r)
R=np.array(R); print('ring loudness of the nine together (already public in the ringdown note), noise part 4 per detector pair removed: ',{x:round(float(np.sqrt(np.maximum(R[:,i]-4,0).sum())),1) for i,x in enumerate((0,4,7,10,13,16,20))})
