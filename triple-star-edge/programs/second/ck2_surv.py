"""lines for ck2_t3 from the sampled orbits. args: codedir ID ndraws Nout node(1 listed,-1 flipped) [lum: q_in override] -> stdout"""
import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
i=sys.argv[2]; n=int(sys.argv[3]); N=float(sys.argv[4]); g=int(sys.argv[5]); lum=float(sys.argv[6]) if len(sys.argv)>6 else 0; O=np.load(D+'mc_%s.npy'%i); T=sample(); j=list(T['id']).index(i); rng=np.random.default_rng(7); R=np.radians
for k,o in enumerate(O[rng.choice(len(O),n,replace=False)]):
    Po,eo,ao,io,Oo,wo,Pi,ei,ai,ii,Oi,wi,plx,mo,mi=o; M1=T['M1'][j]*(1+.08*rng.normal()); m2=mc(np.array((ai/plx)**3/(Pi/365.25)**2),np.array(M1)); m2=max(m2,lum*M1); m3=mc(np.array((ao/plx)**3/(Po/365.25)**2),np.array(M1+m2))
    if g<0: Oi,wi=Oi+180,wi+180
    def vec(inc,Om,w): # rotation matrix columns: pericentre direction and normal
        c,s=np.cos,np.sin; i_,O_,w_=R(inc),R(Om),R(w); p=np.array([c(O_)*c(w_)-s(O_)*s(w_)*c(i_),s(O_)*c(w_)+c(O_)*s(w_)*c(i_),s(w_)*s(i_)]); return p,np.array([s(O_)*s(i_),-c(O_)*s(i_),c(i_)])
    po,no=vec(io,Oo,wo); pi,ni=vec(ii,Oi,wi); J=np.degrees(np.arccos(np.clip(no@ni,-1,1)))
    # frame: outer orbital plane, x along outer pericentre (so w_out=0,node_out=0)
    X,Z=po,no; Y=np.cross(Z,X); nl=np.array([ni@X,ni@Y,ni@Z]); pl=np.array([pi@X,pi@Y,pi@Z]); node=np.array([-nl[1],nl[0],0]); nn=np.hypot(*node[:2]); node=node/nn if nn>1e-9 else np.array([1.,0,0]); dO=np.degrees(np.arctan2(node[1],node[0])); wl=np.degrees(np.arctan2(np.cross(node,pl)@nl,node@pl))
    # mean anomalies at the reference date t=0: M=2 pi t/P - m0 ; inner vector from primary to companion, outer from inner pair to third: both opposite to the photocentre motion, same turn
    print('%s_g%d_%d_J%.0f_e%.3f_x%.3f %.4f %.4f %.4f %.4f %.4f %.2f %.2f 0 %.2f %.2f %.2f %g 0'%(i[:7],g,k,J,eo,np.log10(Po/Pi/MA01(eo,ei,m3/(M1+m2))),m2/M1,m3/(M1+m2),Po/Pi,ei,eo,J,wl,dO,np.degrees(-mi),np.degrees(-mo),N))
