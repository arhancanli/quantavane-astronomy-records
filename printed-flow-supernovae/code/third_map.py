"""Third program: odds with the same galaxy map on both sides, for a map that ends at 200 or 125 Mpc/h; strength of the map"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *
t=pd.read_pickle(B+'work/sample.pkl'); G=np.load(B+'work/grid.npy'); inmean=np.array([9.,-24.,-10.]); A=main(t); C=main(t,src=('z_gal','hsf','csp','z_snid','z_nonSEDm','z_SEDm')); gC=C.sv.where(C.src.isin(['z_gal','hsf','csp']),C.src.where(C.src=='z_snid','z_oth'))
for tag,q,g in (('867',A,None),('1185',C,gC),('without ZTF',main(t,sv=('HSF','CSP')),None),('ZTF',main(t,sv=('ZTF',)),None)):
    s=Sky(q,grp=g); tot,inn,_=mapv(s,G); nn=s.n@s.n.T
    for R in (200.,125.):
        Ce=cov_ext(s.n,s.r,R); e1=cov_ext(np.array([[1.,0,0]]),np.array([0.]),R)[0,0]; res=.15*(s.L-Ce); sh=Ce-e1*nn; o=[]
        for b in (1.,.5,0.):
            P=s.ll(b*inn+s.n@(VW-b*inmean),36**2*nn+sh+res); o.append('map x%.1f: ordinary outside flow %.2f, published outside flow 154+-23 %.2f, both wide %.2f'%(b,P-s.ll(b*inn,Ce+res),P-s.ll(b*inn+s.n@VEXT,23**2*nn+sh+res),P-s.ll(b*inn+s.n@VEXT,Ce+res)))
        print('lnB printed flow against, same inside map on both sides,',tag,'R',R,'ext rms per axis %.0f | '%np.sqrt(e1)+' | '.join(o),flush=True)
    x,V=s.vec(np.hstack([inn[:,None],s.n]),0*s.L); print('   strength of the inside map (1 = published) %.2f +- %.2f'%(x[0],np.sqrt(V[0,0])))
print('RESULT third_map done')
