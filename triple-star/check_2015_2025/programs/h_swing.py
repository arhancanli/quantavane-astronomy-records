# what does ASAS-SN alone say about (a) the clock, (b) the direction and size of the swing, (c) the hour of 8 January?
from r2phot import *; Z=np.load('M_star.npz'); S=frames('star',Z['M']); V=visits(S,Z['M']); T=V['t']; P4=[pars(np.load('top_%s.npz'%v)['X'][0]) for v in('1','1ld')]
two=(np.abs(T-2473.555)<.01)|(np.abs(T-3870.583)<.01); al=np.ones(len(T),bool)
def tmin(d,t0,**k):
    t=np.arange(t0-1.,t0+1.,.01); F=dips(d,t,both=False,**k); 
    if F.min()>-.002: return np.nan
    j=F<.5*F.min(); return (t[j]*F[j]).sum()/F[j].sum()
def anchored(d,s):
    """same star, swing scaled by s, T and P moved so that both TESS dips stay where they are"""
    D=dict(d); a0=[tmin(d,x) for x in(3094.65,4103.64)]
    for _ in range(5):
        a=[tmin(D,x,swing=s) for x in(3094.65,4103.64)]; e=[a0[0]-a[0],a0[1]-a[1]]; dP=(e[1]-e[0])/13; n=np.round((3094.65-D['T'])/D['P']); D['P']+=dP; D['T']+=e[0]-n*dP
        if abs(e[0])+abs(e[1])<2e-3: break
    return D
def chi(M,sel): # chi2 with size free (>=0) and with size 1; 1.2 = chi2/dof of the whole fit
    A,e,_,c,r,k=fit(V,M,sel); B=np.sum(((V['y']-V['o']*1.07-M)[sel]/V['e'][sel])**2); return A,e,r@r/1.2
base=fit(V,np.zeros(len(T))+1e-9,al); 
out={}
for s in(-1.5,-1,-.5,0,.25,.5,.75,1,1.25,1.5,1.75,2):
    r=[]
    for d in P4: D=anchored(d,s); M=dips(D,T,swing=s); r.append((*chi(M,al),*chi(M,~two),tmin(D,4413.8 if s>.2 else 4414.1,swing=s),tmin(D,4491.7,swing=s)))
    out[s]=np.mean(r,0)
c0=[chi(np.where(np.arange(len(T))==0,1e-9,0.),q)[2] for q in(al,~two)]
print('swing | all: size, sigma, gain in chi2 against no dips | without both deep nights: same | Jan 2027 mid, 27 Mar mid (UTC h after 8 Jan 0h / 27 Mar 0h)')
for s,r in out.items(): print('%+.2f | A %.2f %.1f sig gain %.1f | A %.2f %.1f sig gain %.1f | Jan %.3f (%.1f h) Mar %.3f (%.1f h)'%(s,r[0],r[0]/r[1],c0[0]-r[2],r[3],r[3]/r[4],c0[1]-r[5],r[6],(r[6]-4413.5)*24,r[7],(r[7]-4491.5)*24))
print('clock: whole outer orbit moved by dT, swing kept'); 
g=np.arange(-.4,.401,.05); C=[]
for x in g: M=np.mean([dips(d,T,dT=x) for d in P4],0); a=chi(M,al); b=chi(M,~two); C.append((c0[0]-a[2],a[0],c0[1]-b[2],b[0]))
C=np.array(C); print(' dT  :',np.round(g,2).tolist()); print(' gain:',np.round(C[:,0],1).tolist()); print(' no2 :',np.round(C[:,2],1).tolist())
print('period, 2026 TESS dip kept'); g=np.arange(-.02,.0201,.0025); C=[]
for x in g:
    M=np.mean([dips(dict(d,P=d['P']+x,T=d['T']-13*x),T) for d in P4],0); a=chi(M,al); b=chi(M,~two); C.append((c0[0]-a[2],c0[1]-b[2]))
C=np.array(C); print(' dP  :',np.round(g,4).tolist()); print(' gain:',np.round(C[:,0],1).tolist()); print(' no2 :',np.round(C[:,1],1).tolist())
j=np.abs(inph(T))<.35
for a,b in((-300,1400),(1400,2800),(2800,4500)):
    k=j&(T>a)&(T<b); B=[]
    for x in np.arange(-.03,.0301,.001): o=ordinary(T-x); A,e,_,c,r,_=fit(dict(V,M=o),None,k,ord_free=False); B.append((x,r@r/1.2))
    B=np.array(B); q=B[B[:,1]<B[:,1].min()+1]; print('ordinary eclipse clock BTJD %d..%d: %.4f (%.3f..%.3f) n %d'%(a,b,B[B[:,1].argmin(),0],q[0,0],q[-1,0],(k&(np.abs(inph(T))<.11)).sum()))
print('END')
