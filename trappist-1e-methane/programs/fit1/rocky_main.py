"""Main run by RULE.md. usage: rocky_main.py OUT.json ; needs data/fit_10.npz (0.10 um), fit_20.npz (0.20 um), fit_nocm.npz"""
import sys,os,json,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, rocky_joint as RJ, rocky_tmpl as TT
ld=lambda f:{k:v for k,v in np.load(f,allow_pickle=True).items()}; R=ld('data/fit_10.npz'); R2=ld('data/fit_20.npz'); R3=ld('data/fit_nocm.npz'); nm,t,wl=TT.grid(250); nm2,t2,_=TT.grid(250,.2); assert np.allclose(wl,R['wl'])&np.allclose(_,R2['wl']); nm=[tuple(q) for q in nm]
gi={'CO2':0,'CH4':1,'H2O':2}; O=lambda B:[[B[k] for k in range(3) if k!=gi[n[0]]] for n in nm]; ne=len(R['e']); vs=list(R['e']); assert ne==19 and len(R['b'])==15,(ne,len(R['b']))
bad=(R['beta']*R['sg'])[np.abs(wl-4.3).argmin()]; worst=vs[int(np.argmax([np.sqrt(R['C'][np.abs(wl-4.3).argmin()][i,i]) for i in range(ne)]))]; out=dict(worst=worst,names=[list(n) for n in nm]); t0=time.time()
def go(tag,R,mode='joint',sel=None,ell=None,T=t,other=False,keep=False):
    B=RJ.basis3(nm,T); j=RJ.J(R,mode,sel,ell); q=j.hyper(np.array([j.tv(b) for b in B]).T); a,s=(j.ampo(T,O(B)) if other else j.amp(T)[:2]); a3,s3=j.ampo(B,[[B[1],B[2]],[B[0],B[2]],[B[0],B[1]]]); 
    r=j.y-j.tv(B[0])*0; chi=float(r@j.Ky)/ (len(r)-j.nt-4); out[tag]=dict(A=a.tolist(),s=s.tolist(),hyper=q.tolist(),A3=a3.tolist(),s3=s3.tolist(),chi2r=chi)
    print('%-22s star P V D %3.0f %3.0f %3.0f len %.2f err x%.2f chi2r %.2f | CO2 1%% 1bar %+.2f+-%.2f | CH4 6%% 1.5bar %+.2f+-%.2f | H2O 1e-3 1bar %+.2f+-%.2f'%(tag,*q,chi,a3[0],s3[0],a3[1],s3[1],a3[2],s3[2]),flush=True); return j
if __name__=='__main__':
    J0=go('main',R); go('main, other gases free',R,other=True); go('e alone',R,'e'); go('e alone, others free',R,'e',other=True); go('b alone (control)',R,'b'); go('length 0.15',R,ell=.15); go('channels 0.20',R2,T=t2); go('no white term',R3); go('without worst visit',R,sel=[v for v in vs if v!=worst])
    for Tk in (200,300): go(f'air at {Tk} K',R,T=TT.grid(Tk)[1])
    new=[v for v in vs if not v.startswith('01331')]; old=[v for v in vs if v.startswith('01331')]
    go('15 new visits',R,sel=new); go('15 new, e alone',R,'e',sel=new); go('15 new, others free',R,sel=new,other=True); go('4 old visits',R,'e',sel=old); go('even visits',R,sel=vs[::2]); go('odd visits',R,sel=vs[1::2])
    # price: invented bare data sets
    rs=np.random.default_rng(11); L=np.linalg.cholesky(J0.cov(J0.q)); a,s,KB=J0.amp(t); d=1/s**2; Z=[]
    for k in range(20): Z.append(((KB.T@(L@rs.normal(size=(len(L),100))))/d[:,None]/s[:,None]).T)
    Z=np.concatenate(Z); mx=Z.max(1); z=a/s; b=int(z.argmax()); out['price']=dict(best=list(nm[b]),z=float(z[b]),p=float((1+(mx>=z[b]).sum())/(len(mx)+1)),max95=float(np.quantile(mx,.95)),nullmean=float(Z.mean()),nullwidth=float(Z.std()))
    print('best template',nm[b],'z %.2f'%z[b],'chance with price',out['price']['p'],'null mean %.2f width %.2f, 95%% of the null maxima below %.2f'%(Z.mean(),Z.std(),out['price']['max95']))
    var=['main','main, other gases free','e alone','e alone, others free','length 0.15','channels 0.20','no white term','without worst visit','air at 200 K','air at 300 K']; X=np.array([(1-np.array(out[v]['A']))/np.array(out[v]['s']) for v in var]); w=X.min(0); out['excl_main']=X[0].tolist(); out['excl_weak']=w.tolist()
    for g in ('CO2','CH4','H2O'):
        print(g,'excluded at sigma, main / weakest; columns pressure bar',TT.PS)
        for x in TT.FR[g]: print('  %8.0e '%x,' '.join('%5.1f/%4.1f'%(X[0][nm.index((g,x,p))],w[nm.index((g,x,p))]) for p in TT.PS))
    for q in (('CH4',.06,1.5),('CH4',.06,.01)):
        i=nm.index(q); print('Q2',q,{v:(round(out[v]['A'][i],2),round(out[v]['s'][i],2),'excluded %.1f seen %.1f'%((1-out[v]['A'][i])/out[v]['s'][i],out[v]['A'][i]/out[v]['s'][i])) for v in ('15 new visits','15 new, others free','15 new, e alone','4 old visits','main')})
    json.dump(out,open(sys.argv[1],'w')); print('RESULT main run, variants',len(out)-6,'seconds',round(time.time()-t0))
