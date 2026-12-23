"""Complete two-body QUMOND acceleration for a pair in the external field, tabulated; checks: test-body limit, balance of forces, curl."""
import sys,os,time,numpy as np,field as fd
O=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','out')
if __name__=='__main__':
    t0=time.time();log=open(os.path.join(O,'twobody.txt'),'w');say=lambda *a:(print(*a),print(*a,file=log,flush=True))
    ye=fd.ye_of(fd.nu_rar,1.79);ls,F,_=fd.one_body(ls=tuple(range(9)));lr=fd.LR
    from orbits import Pot
    Pt=Pot(ls,F)
    lone=fd.Lone(fd.nu_rar,1.79)
    for u in (1.,3.):                                                                               # test body: with the subtraction this is exact, so integrate the pair with a tiny mass instead
        x=np.array([-u*np.sin(.9),0,-u*np.cos(.9)]);say(f'one light star, u={u}: relative extra acceleration * u^2 for mass fractions 0.02, 0.002, 0.0002',[(lambda A:((A[0]-A[1])*u*u).round(4))(fd.accel2(q,u,.9,fd.nu_rar,ye,lone,rmin=2e-4,nr=180)) for q in (.02,.002,.0002)],'one-body',(lone(x,1.)*u*u).round(4))
    for u in (1.,2.,4.,8.):                                                                         # does the quadrature settle?
        a=[(lambda A:(A[1]-A[0])*u*u)(fd.accel2(.5,u,.9,fd.nu_rar,ye,lone,nr=n,nt=t,nf=f)) for n,t,f in ((100,48,32),(140,64,48),(240,120,90))];say('grid test u',u,[x.round(4) for x in a],'one-body',(lone(np.array([u*np.sin(.9),0,u*np.cos(.9)]),1.)*u*u).round(4))
    if len(sys.argv)>1: sys.exit()
    for nm,m1 in (('q1',.5),('q05',1/3)):
        T=fd.two_body(m1,ls=(0,2,4,6,8) if m1==.5 else tuple(range(9)),log=log);np.savez(os.path.join(O,f'two_{nm}.npz'),**T)
        from scipy.interpolate import CubicSpline
        x=np.log(T['R']);i=list(T['ls']).index(2);der=-CubicSpline(x,T['tl'][list(T['ls'][T['ls']>0]).index(2)])(x,1)/T['R']
        say(nm,'seconds',round(time.time()-t0),'balance m1a1+m2a2 (times u^2), worst',T['balance'].round(6),'; curl test l=2: radial force/from tangential at u=1,3,10',[(round(float(T['al'][i][k]*T['R'][k]**2),4),round(float(der[k]*T['R'][k]**2),4)) for k in (np.argmin(abs(T['R']-q)) for q in (1,3,10))])
        l1,F1,_=fd.one_body(ls=tuple(int(q) for q in T['ls']));l2,F2=fd.join(T);A,B=Pot(l1,F1),Pot(l2,F2);A=Pot(*[q[::2] for q in (l1,F1)]) if len(l1)==9 else A;B0=B;say(nm,'radial pull two-body / one-body (extra factor over Newton in brackets): u, along, across')
        for u in (.5,1.,2.,3.,5.,8.,15.):
            X=np.array([[0,0,u],[u,0,0.]]);p,q=[-.5*((Q(X)[1]*X).sum(1)-(Q(-X)[1]*-X).sum(1)*-1)*u for Q in (A,B)];say(f'   {u:5.1f}  {q[0]/p[0]:.3f} [{q[0]:.3f} {p[0]:.3f}]  {q[1]/p[1]:.3f} [{q[1]:.3f} {p[1]:.3f}]  along-across difference two-body {q[0]-q[1]:+.3f} one-body {p[0]-p[1]:+.3f}')
    say('RESULT twobody done',round(time.time()-t0))
