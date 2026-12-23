"""Frozen pipeline (RULE.md). python -I run_all.py controls   -> k(G), threshold, controls, sensitivity; the box result is written to data/sealed_box.json and NOT printed
python -I run_all.py open -> prints the box"""
import sys,os,json,time,numpy as np,pandas as pd; sys.path.insert(0,'./first_program'); import wdfit as W
from scipy.optimize import minimize
from one import scan
from fovtest import fov
import template as TP
D=W.D; G=W.G0; YRd=365.25; A=pd.read_csv(D+'sampleA.csv')
def base_chi(S,k,nb): 
    B=W.base(S,nb)/ (S['e']*k)[:,None]; y=S['w']/(S['e']*k); Q,_=np.linalg.qr(B); r=y-Q@(Q.T@y); return r@r
def visits(t):
    return np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>1/YRd)+1)     # transits less than a day apart belong together
def prep(S,kf):
    k=kf(S); c5,c7=base_chi(S,k,5),base_chi(S,k,7); nb=7 if c5-c7>=25 else 5; st=W.Star(S,k,nb)
    B=np.linalg.qr(np.column_stack([W.base(S,nb),scan(S)])/st.sig[:,None])[0]; st.QS=B; st.c5,st.c7=c5,c7; return st
def refine(st,r,j):
    """simplex from the best grid point; r = residuals of the base model; returns gain, P(yr), e, orbit constants"""
    S=st.S; sn,cs,t=np.sin(S['psi']),np.cos(S['psi']),S['t']; rr=r@r
    def O(q):
        P=np.exp(np.clip(q[0],np.log(30/YRd),np.log(4500/YRd))); e=.95/(1+np.exp(-q[1])); X,Y=W.kep(t,P,e,q[2]); o=np.array([X*sn,Y*sn,X*cs,Y*cs])/st.sig; return o-(o@st.Q)@st.Q.T,P,e
    def f(q):
        o,_,_=O(q); H=o@o.T; H[np.diag_indices(4)]*=1+1e-9; b=o@r
        try: return rr-b@np.linalg.solve(H,b)
        except np.linalg.LinAlgError: return rr
    P,e,ph=G[j]; e=np.clip(e,.03,.9); m=minimize(f,[np.log(P),np.log(e/(.95-e)),ph],method='Nelder-Mead',options=dict(maxiter=260,xatol=1e-4,fatol=.02,initial_simplex=[[np.log(P),np.log(e/(.95-e)),ph],[np.log(P)+.04,np.log(e/(.95-e)),ph],[np.log(P),np.log(e/(.95-e))+.7,ph],[np.log(P),np.log(e/(.95-e)),ph+.06]])); o,P,e=O(m.x); x=np.linalg.lstsq(o.T,r,rcond=None)[0]; return rr-m.fun,P,e,x
def judge(st,Y,T,plx):
    """Y: (m,n) normalised data. returns dict of arrays: gain, period, a0, mass, counts, chi2/dof after the orbit"""
    R=Y-(Y@st.Q)@st.Q.T; j,d=st.search(R); n=Y.shape[1]; c=(R*R).sum(1); RS=Y-(Y@st.QS)@st.QS.T; sc=c-(RS*RS).sum(1)
    x=np.array([st.orbit(a,r) for a,r in zip(j,R)]); a=np.array([W.a0(v) for v in x]); P=G[j,0].copy(); ecc=G[j,1].copy()
    for i in np.flatnonzero(d>=T):
        g_,p_,e_,x_=refine(st,R[i],j[i]); 
        if g_>d[i]: d[i],P[i],ecc[i],a[i]=g_,p_,e_,W.a0(x_)
    m=np.array([W.mass(q,plx,p) for q,p in zip(a,P)]); red=(c-d)/(n-st.B.shape[1]-7); d=d/np.maximum(red,1); sc=sc/np.maximum(red,1)
    ok=(d>=T)&(red<1.5)&(sc<.7*d); return dict(gain=d,P=P*YRd,e=ecc,a0=a,m=m,red=red,sc=sc,ok=ok,j=j)
def kfun(Ss):
    g=np.array([S['g'] for S in Ss]); r=np.array([base_chi(S,1.,5)/(len(S['t'])-5) for S in Ss]); b=np.quantile(g,np.linspace(0,1,8)); mid=[];kk=[]
    for lo,hi in zip(b[:-1],b[1:]): q=(g>=lo)&(g<=hi); mid.append(np.median(g[q])); kk.append(np.sqrt(np.percentile(r[q],41)))
    return (lambda x:float(np.interp(x,mid,kk))),mid,kk
def main():
    t0=time.time(); rng=np.random.default_rng(20261223); S={};bad=[]
    for i in A.GaiaEDR3:
        if os.path.exists(D+'ea/%d.npz'%i):
            s=W.load(i); 
            if len(s['t'])>=25: S[i]=s
            else: bad.append(i)
    C={}
    for f in os.listdir(D+'ctl'):
        s=W.load(f[:-4],'ctl/')
        if len(s['t'])>=30: C[int(f[:-4])]=s
    ids=list(S); TT,F=TP.get(ids,list(S.values())); np.savez(D+'template.npz',T0=TT[0],T1=TT[1])
    for q,i in enumerate(ids): TP.attach(S[i],F[i],TT[1-q%2])
    for i in C: TP.attach(C[i],fov(i,'ctl/'),TT[i%2])
    c1=np.array([TP.chi(S[i],1.,True) for i in ids]); gg=np.array([S[i]['g'] for i in ids]); nn=np.array([S[i]['nu'] for i in ids]); nn=np.where(np.isfinite(nn),nn,1.6); KS={}
    for q,i in enumerate(ids): o=np.argsort(((gg-gg[q])/.4)**2+((nn-nn[q])/.04)**2); o=o[o!=q][:40]; KS[id(S[i])]=float(np.sqrt(max(np.percentile(c1[o],41),.9)))
    _,mid,kk=kfun(list(S.values())); kc,mc,kkc=kfun(list(C.values())); print('k of the white dwarfs: 10%%, median, 90%%: %s'%np.round(np.quantile(list(KS.values()),[.1,.5,.9]),2)); print('stars',len(S),'too few transits',len(bad),'controls',len(C)); print('k(G) white dwarfs',dict(zip(np.round(mid,2),np.round(kk,3)))); print('k(G) controls',dict(zip(np.round(mc,2),np.round(kkc,3))),flush=True)
    rows=[]; nul=[]; inj=[]; M=60; NS=25; plxg=dict(zip(A.GaiaEDR3,A.Plx)); st_all={}
    for q,(i,s) in enumerate(S.items()):                        # shuffled null
        st=prep(s,lambda q:KS[id(q)]); R=st.res(st.y); v=visits(s['t']); red=(R@R)/(len(R)-st.nb); r=R/np.sqrt(max(red,1)); Y=[]
        for _ in range(NS): o=rng.permutation(len(v)); Y.append(r[np.concatenate([v[a] for a in o])]*rng.choice([-1,1]))
        Y=np.array(Y); Y-=(Y@st.Q)@st.Q.T; nul+=list(st.search(Y)[1])
    nul=np.array(nul); Ta=float(np.quantile(nul,1-1/4000)); print('shuffled null: %d searches, median %.1f, 99%% %.1f, 1 in 4000 %.1f'%(len(nul),np.median(nul),np.quantile(nul,.99),Ta),'%.0f s'%(time.time()-t0),flush=True)
    cg=[]
    for i,s in C.items():
        x=np.linalg.lstsq(W.base(s,5)/s['e'][:,None],s['w']/s['e'],rcond=None)[0]
        if x[2]>=2: continue
        st=prep(s,lambda q:kc(q['g'])); near=A[abs(A.Gmag-s['g'])<.3]; pw=float(rng.choice(near.Plx)) if len(near) else 40.; z=judge(st,st.y[None],Ta,pw); cg.append((i,s['g'],s['nu'],x[2],st.nb,float(z['gain'][0]),float(z['P'][0]),float(z['a0'][0]),float(z['red'][0]),float(z['sc'][0]),bool(z['ok'][0]),float(z['m'][0]),pw))
    cg=pd.DataFrame(cg,columns='id G nu plx nb gain P a0 red scan ok mJ pw'.split()); cg.to_csv(D+'controls.csv',index=False); lp=cg.P.between(250,3000); q=cg[lp&(cg.gain<100)]; Tb=float(q.gain.quantile(.98)) if len(q) else 0.; T=Ta; T0=T
    print('quiet controls %d: gain median %.1f; best period 250-3000 d: %d, of these above 100 (real pairs) %d, the rest 98%% at %.1f, max %.1f; all periods above shuffle level %d'%(len(cg),cg.gain.median(),lp.sum(),(lp&(cg.gain>=100)).sum(),Tb,q.gain.max() if len(q) else 0,(cg.gain>Ta).sum()),'-> T = %.1f'%T,flush=True)
    for q,(i,s) in enumerate(S.items()):
        st=prep(s,lambda q:KS[id(q)]); plx=plxg[i]; x=np.linalg.lstsq(W.base(s,5)/s['e'][:,None],s['w']/s['e'],rcond=None)[0]; z=judge(st,st.y[None],T,plx); r=dict(id=i,G=s['g'],nu=s['nu'],n=len(s['t']),span=s['t'][-1]-s['t'][0],plx=x[2],plx_gf=plx,pmra=x[3],pmdec=x[4],nb=st.nb,c5=st.c5/(len(s['t'])-5),g7=st.c5-st.c7,**{k:float(z[k][0]) for k in z}); 
        m=np.exp(rng.uniform(np.log(2),np.log(13),M)); P=np.exp(rng.uniform(0,np.log(6),M)); e=rng.beta(.867,3.03,M); X=np.array([W.wob(s['t'],s['psi'],P[a],min(e[a],.95),rng.uniform(),m[a],plx,ci=rng.uniform(-1,1),om=rng.uniform(0,2*np.pi),Om=rng.uniform(0,2*np.pi)) for a in range(M)])
        # injected planets meet the whole pipeline: base model choice included
        k=KS[id(s)]; sig=s['e']*k; yb=st.y.copy()
        if z['ok'][0] and 1<=z['m'][0]<20 and 250<=z['P'][0]<=3000: yb=yb-st.O[z['j'][0]].T@(st.O[z['j'][0]]@st.res(st.y))       # a star with its own box signal: remove it first
        Y=yb+X/sig; s5=W.Star(s,k,5,G) if st.nb==7 else st; s7=W.Star(s,k,7,G) if st.nb==5 else st
        for u in(s5,s7): u.QS=np.linalg.qr(np.column_stack([W.base(s,u.nb),scan(s)])/sig[:,None])[0]
        c5=((Y-(Y@s5.Q)@s5.Q.T)**2).sum(1); c7=((Y-(Y@s7.Q)@s7.Q.T)**2).sum(1); use7=c5-c7>=25; ok=np.zeros(M,bool); mm=np.zeros(M); PP=np.zeros(M); aa=np.zeros(M); gg=np.zeros(M)
        for u,w in((s5,~use7),(s7,use7)):
            if w.any(): zz=judge(u,Y[w],T,plx); ok[w]=zz['ok']; mm[w]=zz['m']; PP[w]=zz['P']; aa[w]=zz['a0']; gg[w]=zz['gain']
        found=ok&(mm>=1)&(mm<=20)&(PP>=250)&(PP<=3000); at=(P*P*(.62+m*W.MJ))**(1/3)*m*W.MJ/(.62+m*W.MJ)*plx; r['C']=float(found.mean()); r['Cdet']=float(ok.mean()); rows.append(r); inj+=list(zip([i]*M,m,P*YRd,e,at,ok,found,mm,PP,aa,gg,use7))
        if q%50==0: print(q,'%.0f s'%(time.time()-t0),flush=True)
    R=pd.DataFrame(rows); I=pd.DataFrame(inj,columns='id m P e a0 ok found mfit Pfit a0fit gain use7'.split()); I.to_csv(D+'inject.csv',index=False)
    box=R.ok.astype(bool)&R.P.between(365.25,2191.5)&R.m.between(2,13); near=R.ok.astype(bool)&R.P.between(250,3000)&R.m.between(1,20)
    json.dump(dict(T=T,box=R[box].to_dict('records'),near=R[near&~box].to_dict('records')),open(D+'sealed_box.json','w'),indent=1,default=float); R.to_csv(D+'sealed_results.csv',index=False)
    o=pd.read_csv(D+'wd60_orb.csv'); o=o[(o.period.between(40,2000))&(o.significance>10)&o.source_id.isin(R.id)].drop_duplicates('source_id'); h=o.merge(R[['id','P','ok','gain','red']],left_on='source_id',right_on='id'); good=(abs(h.P/h.period-1)<.1)&(h.gain>=T); print('C1 known orbits in the sample %d, same period within 10%%: %d'%(len(h),good.sum())); print(h[~good][['source_id','period','P','gain','red','significance']].round(1).to_string(index=False))
    w=R[R.id==4698424845771339520]; print('C2 WD 0141-675 gain %.1f (T %.1f), counts: %s'%(w.gain.iloc[0],T,bool(w.ok.iloc[0]))); cb=cg.ok&cg.P.between(365.25,2191.5)&cg.mJ.between(2,13); cn=cg.ok&cg.P.between(250,3000)&cg.mJ.between(1,20); print('C3 control stars that land in the box: %d of %d (%.2f percent); in the wide box %d; best period 1-6 yr and counted, any mass: %d'%(cb.sum(),len(cg),100*cb.mean(),cn.sum(),(cg.ok&cg.P.between(365.25,2191.5)).sum())); print('   controls with best period 250-3000 d and gain T to 100: %d of %d; all periods T to 100: %d'%((lp&(cg.gain>T)&(cg.gain<100)).sum(),len(cg),((cg.gain>T)&(cg.gain<100)).sum()))
    f=I[I.found]; print('C4 fitted/true orbit size, median %.3f (16-84%%: %.2f-%.2f); mass ratio %.2f'%((f.a0fit/f.a0).median(),*np.quantile(f.a0fit/f.a0,[.16,.84]),(f.mfit/f.m).median()))
    d=pd.read_csv(D+'wd60.csv',usecols=['source_id','parallax','parallax_error']); d=d.merge(R[['id','plx','c5']],left_on='source_id',right_on='id'); d=d[(d.c5<1.5)&(d.parallax>0)]; z=(d.plx-d.parallax)/d.parallax_error; print('C5 parallax: %d stars, median diff %.4f mas, robust scatter in Gaia sigmas %.2f'%(len(d),(d.plx-d.parallax).median(),1.4826*np.median(abs(z-np.median(z)))))
    print('N_eff = %.1f of %d stars; C6 by mass 2-5: %.2f, 5-13: %.2f; by period 1-2 yr %.2f, 2-4 yr %.2f, 4-6 yr %.2f'%(R.C.sum(),len(R),I[I.m<5].found.mean(),I[I.m>=5].found.mean(),I[I.P<730].found.mean(),I[I.P.between(730,1461)].found.mean(),I[I.P>1461].found.mean())); print('RESULT done %.0f s'%(time.time()-t0))
if __name__=='__main__':
    if sys.argv[1]=='controls': main()
    else: print(open(D+'sealed_box.json').read())
