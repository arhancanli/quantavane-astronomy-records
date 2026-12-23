"""Third program: the supernovae inside CosmicFlows-4 with the same method"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *
t=pd.read_pickle(B+'work/sample.pkl'); A=main(t); g=pd.read_csv(D+'cf4/snia_gal.tsv',sep='\t',comment='#').iloc[2:].apply(pd.to_numeric,errors='coerce').dropna(subset=['RAJ2000','DMsnIa']); P=SkyCoord(g.RAJ2000.values*u.deg,g.DEJ2000.values*u.deg).galactic
be=369.82/c; zc=g.Vcmb.values/c; zh=(1+zc)*np.sqrt(1-be*be)/(1+be*(gx(P.l.deg,P.b.deg)@gx(264.021,48.253)))-1
q=pd.DataFrame(dict(sv='CF4SN',nm=g.PGC.astype(str).values,ra=g.RAJ2000.values,de=g.DEJ2000.values,zh=zh,ez=1e-4,src='cf4',m=g.DMsnIa.values,x1=0.,col=0.,mass=np.nan,ebv=.05,S00=g.e_DMsnIa.values**2,S11=0.,S22=0.,S01=0.,S02=0.,S12=0.,l=P.l.deg,b=P.b.deg,zc=zc,cf4=False,dup=False)); q['t']=np.nan; print('CF4 supernova galaxies',len(q),'median quoted error',g.e_DMsnIa.median())
def med(s): 
    e=s.y-s.X@np.linalg.lstsq(s.X,s.y,rcond=None)[0]; return e/np.sqrt(s.out+(300*s.F)**2)
S=Sky.__init__
def show(tag,d):
    s=Sky(d); k=np.abs(med(s))<4; s=Sky(d[k].reset_index(drop=True)) if (~k).any() else s; U,E,_=s.sphere(); x,V=s.vec((s.n@AX)[:,None],0*s.L); print('%-44s n %4d (cut %d at 4 sigma) lnB %5.2f sphere %4.0f +- %3.0f simple %4.0f +- %3.0f vector %s scatter %s'%(tag,s.N,(~k).sum(),s.lnB(),U@AX,np.sqrt(AX@E@AX),x[0],np.sqrt(V[0,0]),U.round(0),{a:round(b,3) for a,b in s.sig.items()}),flush=True)
w=q[(q.zc>.015)&(q.zc<.0678)&(np.abs(q.b)>7)].reset_index(drop=True); show('CF4 own supernovae, .015-.0678',w); show('CF4 own supernovae, .015-.0338',w[w.zc<.0338].reset_index(drop=True)); show('CF4 own supernovae, .0338-.0678',w[w.zc>=.0338].reset_index(drop=True))
show('867 later',A)
print('RESULT third_cf4 done')
