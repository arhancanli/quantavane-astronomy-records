exec(open('e_blind.py').read().split("if __name__=='__main__'")[0])
G=np.arange(77.19,78.2,.002); Tm=np.mean([ (lambda d:d['T']+13*d['P']-4103.6)(pars(np.load('top_%s.npz'%v)['X'][0])) for v in('1','1cut','1ld','1lin')]); print('clock of the published model on this scale: %.3f'%Tm)
def hit(O): i=O[:,0].argmax(); return abs(G[i]-77.613)<.0061 and abs(O[i,1]-Tm)<.13
base=prepv('star'); V0=[('2+ frames, without 2473.555',base),('all visits',prepv('star',False,False)),('all but 2473.555',prepv('star',False,True))]; k=np.abs(base[0]-3870.583)>.01; V0.append(('2+ frames, without both deep nights',tuple(x[k] for x in base))); k2=k&(np.abs(base[0]-3094.7)>.6); V0.append(('and without the TESS night',tuple(x[k2] for x in base)))
for n,(t,y,w) in V0:
    O=scan(t,y,w,G); print('%-38s n %d: best clocks (P, z, time, size)'%(n,len(t)),tops(G,O,3),'TESS cell on top' if hit(O) else 'TESS cell NOT on top'); 
    a=scan(t,y,w,np.array([77.6132])); 
    # all phases at the published period
    s=np.sin(2*np.pi*(t-TI)/PI); Z=[]
    for x in np.arange(0,77.61,.15): u=(t+H0*s-4103.6-Tm-x+38.8)%77.6132-38.8; m=-D0*np.clip(1-np.abs(u)/W0,0,1); D=(m*m*w).sum(); Z.append((m*y*w).sum()/max(D,1e-9)**.5)
    Z=np.array(Z); far=np.r_[Z[8:-8]]; print('      at 77.613 d: published clock %.1f sigma, %d other clocks sd %.2f max %.2f'%(Z[0],len(far),far.std(),far.max()),flush=True)
t,y,w=base; h=0; mx=[]
for k in range(1500): p=np.random.default_rng(k).permutation(len(t)); O=scan(t,y[p],w[p],G); h+=hit(O); mx.append(O[:,0].max())
print('shuffled 1500 times: best clock falls on the TESS clock (+-0.006 d, +-0.13 d) in',h,'; max z over 5.5 in',(np.array(mx)>=5.5).sum())
print('END')
