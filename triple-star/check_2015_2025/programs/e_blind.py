import sys
from r2phot import *; Z=np.load('M_star.npz'); M=Z['M']; S=frames('star',M)
P0=77.6132; d0=pars(np.load('top_1.npz')['X'][0]); H0=d0['aA']/(2*np.pi*d0['ao']/P0); print('swing H %.3f d'%H0,'aA %.2f ao %.1f'%(d0['aA'],d0['ao'])); W0=.29; D0=.029
def prepv(name,only2=True,drop=True):
    s=S if name=='star' else frames(name); V=visits(s,M if name=='star' else np.zeros(len(s['t']))); A,e,B,c,r,k=fit(V,ord_free=True) if name=='star' else (0,0,(0,0),1,V['y']/V['e'],None); y=V['y']-(B[0]*V['o'] if name=='star' else 0)
    for c in np.unique(V['cb']): j=V['cb']==c; y[j]-=np.average(y[j&V['quiet']],weights=1/V['e'][j&V['quiet']]**2) if (j&V['quiet']).sum()>5 else 0
    k=(np.abs(inph(V['t']))>.115)&(np.abs(y)<.2)&((V['n']>=2) if only2 else True); 
    if drop: k&=~((np.abs(V['t']-2473.555)<.01)&(V['cb']=='bjg'))
    return V['t'][k],y[k],1/(V['e'][k]*1.09)**2
def scan(t,y,w,PP,turn=1,bw=.06):
    s=np.sin(2*np.pi*(t-TI)/PI); out=np.zeros((len(PP),3)); 
    for i,P in enumerate(PP):
        q=(P/P0)**(1/3); tp=((t+turn*H0*q*s-4103.6)/P)%1; nb=int(P/bw); b=np.minimum((tp*nb).astype(int),nb-1); wy=np.bincount(b,w*y,nb); ww=np.bincount(b,w,nb); h=int(W0*q/bw); tr=np.clip(1-np.abs(np.arange(-h,h+1))*(P/nb)/(W0*q),0,1)*(-D0)
        num=np.convolve(np.r_[wy[-h:],wy,wy[:h]],tr,'valid'); den=np.convolve(np.r_[ww[-h:],ww,ww[:h]],tr**2,'valid'); z=np.where(den>0,num/np.sqrt(np.maximum(den,1e-9)),0); z[den<4.]=0; j=z.argmax(); a=(j+.5)/nb*P; a=a-P if a>P/2 else a; out[i]=z[j],a,num[j]/den[j]
    return out
def grid(a,b): 
    g=[a]
    while g[-1]<b: g.append(g[-1]*(1+.05/2300))
    return np.array(g)
def tops(PP,O,n=6):
    r=[]
    for i in np.argsort(-O[:,0]):
        if all(abs(PP[i]/x[0]-1)>.0015 for x in r): r.append((round(float(PP[i]),3),round(float(O[i,0]),1),round(float(O[i,1]),2),round(float(O[i,2]),2)))
        if len(r)==n: break
    return r
if __name__=='__main__':
    t,y,w=prepv('star'); print('visits with 2+ frames',len(t)); G=np.arange(77.2,78.2,.002); O=scan(t,y,w,G); print('Gaia window 77.2-78.2, phase free: (P, z, time offset from 4103.6, size)',tops(G,O,3)); 
    U=[]
    for k in range(400): rng=np.random.default_rng(k); p=rng.permutation(len(t)); U.append(scan(t,y[p],w[p],G[::5])[:,0].max())
    print('   shuffled 400 times (coarser grid): max z median %.1f 99%% %.1f highest %.1f'%(np.median(U),np.percentile(U,99),max(U)),flush=True)
    for a,b in((40,160),):
        PP=grid(a,b); O=scan(t,y,w,PP); print('blind',a,b,len(PP),'periods:',tops(PP,O),flush=True); np.savez('blind.npz',P=PP,O=O)
        for tn in(-1,0): Q=scan(t,y,w,PP,turn=tn); print('  turn',tn,tops(PP,Q,3),flush=True)
        for n in('comp0','comp1','comp2'): a_=prepv(n); print('  ',n,tops(PP,scan(*a_,PP),2),flush=True)
        for k in range(3): p=np.random.default_rng(k).permutation(len(t)); print('   shuffled',tops(PP,scan(t,y[p],w[p],PP),1),flush=True)
    print('END')
