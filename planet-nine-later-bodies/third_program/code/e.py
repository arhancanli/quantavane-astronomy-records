import sys,functools; print=functools.partial(print,flush=True); exec(open('code/b.py').read().split("if __name__")[0])
r30=rr>30; since=jd>Time('2016-01-01').jd; old=jd<J21; c80=(rr>30)&(rr<80); J=lambda x:1/x; S7=[n for n in NEW if '35' not in n]; z=np.load('data/b_state.npz'); inn=(BC>D(7.))&(BC<D(118.6)); T={n:throw(B[n]) for n in OLD+NEW}
def exps(H): 
    g=H.sum(1); q=g*np.exp(1.8*np.cos(BC-D(62.))); return g[inn].sum(),q[inn].sum()/q.sum()
for lab,m,lat in (('raw all',r30,0),('lat-corr all',r30,1),('lat-corr since 2016',c80&since,1),('lat-corr within 1.5 y',None,1)):
    H={n:hist(T[n],Cov(m if m is not None else c80&(np.abs(jd-B[n]['jd'])<548),lat)) for n in NEW}; e=np.array([exps(H[n]) for n in S7]); 
    print('%-22s SEVEN: chance %.2f, cluster %.2f of 7; 1 or fewer: chance %.2f, cluster %.4f'%(lab,e[:,0].sum(),e[:,1].sum(),pb(e[:,0])[:2].sum(),pb(e[:,1])[:2].sum()))
    if m is not None:
        L={n:L2(B[n],H[n]) for n in NEW}; P=z['P%d'%lat]; ho={n:L2(B[n],hist(T[n],Cov(r30&old,lat))) for n in OLD}; print('     leave one out of seven:',{n[2:]:round(float(J(bf(P,[L[k] for k in S7 if k!=n])))) for n in S7},'| all 18 for a free cluster %.2f to 1'%np.exp(lse(sum(ho.values())+sum(L[n] for n in S7))-2*np.log(len(TH))))
C={n:L1(B[n]) for n in NEW}; print('place given, seven, leave one out (hypothesis from maps):',{n[2:]:round(float(J(bf(z['P0'],[C[k] for k in S7 if k!=n])))) for n in S7},'| (all place given):',{n[2:]:round(float(J(bf(z['c4'],[C[k] for k in S7 if k!=n]))),1) for n in S7})
ub=np.unique(blk[c80&since]); out=[]
for _ in range(80):
    w=np.zeros(int(blk.max())+1); np.add.at(w,ub[rng.integers(0,len(ub),len(ub))].astype(int),1); w=w[blk.astype(int)]; out.append(J(bf(z['P1'],[L2(B[n],hist(T[n],Cov(c80&since&(w>0),1,w))) for n in S7])))
print('surveys drawn again, seven: 5, 50, 95 percent',np.round(np.percentile(out,[5,50,95]),0)); print('sec %.0f'%(time.time()-t0))
