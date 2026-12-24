"""Templates of clear atmospheres on the analysis channels, 1.65-5.15 um (rocky_model.py with the second line lists added)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, rocky_model as M
M.GR=np.arange(1900,6080,.002)
def tables(T):
    f=M.R0+f'data/xsw_{T}.npz'
    if os.path.exists(f): z=np.load(f); return {k:z[k] for k in z.files}
    rs=np.random.default_rng(2); lam=np.sort(rs.uniform(1.65,5.15,60000)); ix=np.clip(((1e4/lam-1900)/.002).astype(int),0,len(M.GR)-1); X={'nu':M.GR[ix]}
    for b,fs,r in (('CO2',('co2_nir','co2_n2'),1.),('CH4',('ch4_nir','ch4_n2'),1.5),('H2O',('h2o_nir','h2o_n2'),1.5)): X[b]=np.log(np.array([sum(M.lbl(q+'.par',M.MW[b],T,10**p,r)[ix] for q in fs) for p in M.LP])).astype(np.float32)
    np.savez(f,**X); return X
PS=[1e-3,3e-3,1e-2,3e-2,.1,.3,1.,3.,10.]; FR=dict(CO2=[1e-6,1e-5,1e-4,4e-4,1e-3,1e-2,.1,1.],CH4=[1e-6,1e-5,1e-4,1e-3,1e-2,.06,.3,1.],H2O=[1e-6,1e-5,1e-4,1e-3,1e-2])
def grid(T,step=.1,pl='e'):
    f=M.R0+f'data/tmpl_{pl}_{T}_{step}.npz'
    if os.path.exists(f): z=np.load(f,allow_pickle=True); return list(z['name']),z['t'],z['wl']
    X=tables(T); ed=np.arange(1.65,5.1501,step); nm=[];t=[]
    for g in FR:
        for x in FR[g]:
            for p in PS: nm.append((g,x,p)); t.append(M.bins(*M.depth(X,{g:x},p,T=T,pl=pl),ed))
    for g,x,p in (('CH4',.06,1.5),('CH4',.06,.01)): nm.append((g,x,p)); t.append(M.bins(*M.depth(X,{g:x},p,T=T,pl=pl),ed))
    nm=np.array(nm,dtype=object); np.savez(f,name=nm,t=np.array(t),wl=(ed[1:]+ed[:-1])/2); return list(nm),np.array(t),(ed[1:]+ed[:-1])/2
if __name__=='__main__':
    for T in (250,200,300): n,t,w=grid(T); print(T,len(n),t.shape,'CO2 1% 1 bar',np.round(t[[tuple(q)==('CO2',.01,1.) for q in n].index(True)]).astype(int),flush=True)
    n,t,w=grid(250,.2); print('RESULT templates',len(n),np.isfinite(t).all())
