from r2phot import *; Z=np.load('M_star.npz'); S=frames('star',Z['M']); V=visits(S,Z['M']); T=V['t']; al=np.ones(len(T),bool); bad=(np.abs(T-2473.555)<.01)&(V['cb']=='bjg'); two=bad|(np.abs(T-3870.583)<.01)
# frames of the two deep nights
C={n:load(n) for n in('comp0','comp1','comp2','comp3')}; fr={n:frames(n) for n in C}
for lo,hi in((2473.2,2473.7),(3870.4,3870.8)):
    for i in np.where((S['t']>lo)&(S['t']<hi))[0]: print('frame %.4f %s y %+.3f err %.3f limit %.1f q %d |'%(S['t'][i],S['img'][i],S['y'][i],S['e'][i]/S['f'][i],S['lim'][i],S['q'][i]),[(n[-1],round(float(fr[n]['y'][np.where(fr[n]['img']==S['img'][i])[0][0]]),3)) if S['img'][i] in set(fr[n]['img']) else (n[-1],None) for n in C])
j=S['q']==192; qy=S['y'][j&S['quiet']]; print('quality-192 frames outside eclipses n %d scatter %.3f std %.3f lowest %s ; bj normal frames scatter %.3f'%(len(qy),1.4826*np.nanmedian(np.abs(qy)),np.nanstd(qy),np.round(np.sort(qy)[:4],3),1.4826*np.nanmedian(np.abs(S['y'][(S['cam']=='bj')&(S['q']==0)&S['quiet']]))))
# side of the swing
s=np.sin(2*np.pi*(T-TI)/PI); far=np.abs(V['M'])<1e-6
for n,k in(('January side (dip comes early)',s>.3),('TESS side (dip comes late)',s<-.3),('between',np.abs(s)<=.3)):
    for m,x in(('all but the bad frame',~bad),('without both nights',~two)): A,e,_,_,_,_=fit(V,V['M'],(k|far)&x); w=k&x&(V['M']<-.005); print('%-32s %-22s A %.2f+-%.2f (%.1f) visits %d passages %d'%(n,m,A,e,A/e,w.sum(),len(set(np.round((T[w]-4103.6)/77.613)))))
k=V['M']<-.005; print('phi of January: %.2f'%inph(4413.766),'| visits below -0.5%%: %d, fainter %d, passages %d'%(k.sum(),(V['y'][k]-1.07*V['o'][k]<0).sum(),len(set(np.round((T[k]-4103.6)/77.613)))))
# chance by shuffling quiet visits inside each camera (keeps every camera's real tails)
rng=np.random.default_rng(4)
for n,x in(('without bad frame',~bad),('without both nights',~two)):
    y=V['y']-1.07*V['o']; w=1/V['e']**2; tru=(y*V['M']*w)[x].sum(); hits=0; N=20000; idx=np.where(x&(V['M']<-.002))[0]; pools=[np.where((V['cb']==V['cb'][i])&V['quiet'])[0] for i in idx]; X=sum(V['M'][i]*w[i]*0+V['M'][i]/V['e'][i]*(y[p]/V['e'][p])[rng.integers(len(p),size=N*50)] for i,p in zip(idx,pools)); print('random quiet visits put into the dips (%s): true %.1f, random sd %.2f -> %.1f sd, as high %d of %d'%(n,tru,X.std(),(tru-X.mean())/X.std(),(X>=tru).sum(),len(X)))
# do the tilts allowed by the dips alone fit? A=1, chi2 gain
base=lambda M,x:fit(V,M,x)
def gain(M,x): r=(V['y']-1.07*V['o'])[x]; e=V['e'][x]; return ((r/e)**2).sum()/1.2-(((r-M[x])/e)**2).sum()/1.2
R=[]
for v in('1','1lin'):
    X=chain(v); X=X[np.random.default_rng(8).choice(len(X),45,replace=False)]
    for q in X: d=pars(q); M=dips(d,T); R.append((shapechi(d),gain(M,~bad),np.degrees(np.arctan2(np.hypot(q[14],q[10]),1)),*fit(V,M,~bad)[:2]))
    for q in np.load('top_%s.npz'%v)['X'][:8]: d=pars(q); M=dips(d,T); R.append((shapechi(d),gain(M,~bad),np.degrees(np.arctan2(np.hypot(q[14],q[10]),1)),*fit(V,M,~bad)[:2]))
R=np.array(R); o=np.argsort(R[:,0]); 
for a,b in((0,12),(12,40),(40,150),(150,1e9)): k=(R[:,0]>=a)&(R[:,0]<b); print('samples with eclipse-shape chi2 %g..%g: n %d, ASAS-SN gain with size 1: median %.1f (%.1f..%.1f), size %.2f..%.2f, tilt median %.1f'%(a,b,k.sum(),*( (np.median(R[k,1]),R[k,1].min(),R[k,1].max(),R[k,3].min(),R[k,3].max(),np.median(R[k,2])) if k.any() else (0,)*6)))
np.savez('side.npz',R=R)
# printed sentence: backward turn = January 9 h later?
X=chain('-1'); D=[pars(q) for q in X[np.random.default_rng(1).choice(len(X),500,replace=False)]]; c=np.array([shapechi(d) for d in D]); 
for i in np.argsort(c)[:5]:
    r=[]
    for t0 in(3094.65,4103.64,4414.1,4491.7): t=np.arange(t0-.9,t0+.9,.005); F=dips(D[i],t,turn=-1); r+=[t[F.argmin()],-100*F.min()]
    print('backward chain chi2 %.1f:'%c[i],np.round(r,2).tolist(),'ASAS-SN size %.2f+-%.2f'%fit(V,dips(D[i],T,turn=-1),~bad)[:2])
