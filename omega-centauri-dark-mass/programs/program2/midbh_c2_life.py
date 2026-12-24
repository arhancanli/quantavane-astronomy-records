import numpy as np
def trh(M,rh,m,g=.4): N=M/m; return .14*N/np.log(np.maximum(g*N,2.))*np.sqrt(rh**3/(4.30091e-3*M))*.9778   # Myr, Maoz 1998 = BT87
if __name__=='__main__':
    print('check lane formula for M 4e4 a .02 m 20: lane %.2f Myr'%(300*.138*np.sqrt(2000)*(1.305*.02)**1.5/(np.sqrt(20*4.4985e-3)*np.log(200))),'Maoz %.2f'%(300*trh(4e4,.0261,20)),' core collapse 16 t_rh %.2f Myr'%(16*trh(4e4,.0261,20)))
    for M,rh in ((3e4,.013),(3e4,.026),(4e4,.026),(4e4,.04),(6e4,.1),(8e4,.2),(1.3e5,.4),(2e5,.8),(2.5e5,2.4)):
        print('M %.2g rh %.3f'%(M,rh),' | '.join('m %g: t_rh %.3f, 16x %.2f, 300x %.0f Myr'%(m,trh(M,rh,m),16*trh(M,rh,m),300*trh(M,rh,m)) for m in (1.4,5,10,20,40)))
