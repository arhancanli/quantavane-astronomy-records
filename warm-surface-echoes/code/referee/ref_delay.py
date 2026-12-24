import numpy as np
G=4.925490947641267e-6; lP=1.616255e-35
def f(a,M):
    rp=1+np.sqrt(1-a*a); rm=2-rp; L=M*G*299792458.
    form=4*(1+1/np.sqrt(1-a*a))*np.log(1.8*M*1.98841e30/2.176434e-8)
    # light ring co-rotating
    rl=2*(1+np.cos(2/3*np.arccos(-a))); rs=lambda r,d=None: r+2/(rp-rm)*(rp*np.log((d if d is not None else r-rp)/2)-rm*np.log((r-rm)/2)); o=[]
    for th in (0,np.pi/2):
        S=rp*rp+(a*np.cos(th))**2; d=(lP/L)**2*(rp-rm)/(4*S)
        for r in (rl,3.): o.append(2*(rs(r)-rs(rp,d)))
    print('a %.2f M %.0f: formula %.1f M = %.4f s; exact 2|r*| for one Planck length (pole/equator, light ring/3M): '%(a,M,form,form*M*G),['%.1f (%+.1f%%)'%(x,100*(x/form-1)) for x in o], '| surface 1/10 or 10 Planck lengths: %+.1f%%'%(100*(4*rp*2/(rp-rm)*np.log(10))/form))
f(.68,68.3); f(.68,79.2); f(.565,101.); f(.46,100.4)
