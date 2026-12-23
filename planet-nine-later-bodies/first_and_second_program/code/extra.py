"""After the opening. Same frozen functions, less memory (the run of main.py real stopped in the wider list for lack of memory: arrays above 1 GB). Items marked ADDED were not in RULE.md."""
exec(open('code/main.py').read().split("if MODE=='sim':")[0]); from scipy.stats import beta,binom
def light(old,new,seed,bf=J21,nth=1500,n=3000,**kw):
    rng=np.random.default_rng(seed); P,ev,L=posterior([BY[x] for x in old],[cloud(BY[x],finds(before=bf,excl=x),rng,n=20000) for x in old]); th=draw(P,nth,rng); A=[];B=[];cl=[]
    for x in new:
        o=BY[x]; c=cloud(o,finds(excl=x),rng,n=n); s=np.sin(o['el'][2])/np.sin(SIG); f=lf(th,c[0][:,0],c[1][:,0],s); nm=np.log(np.exp(f).mean(0)); v,O=real(o); a,b=score(lf(th,v,O,s)[None],nm); A.append(a[0]);B.append(b[0]); cl.append((c[0][:,0],c[1][:,0],s))
    return P,ev,L,th,np.array(A),np.array(B),cl
if MODE=='a':
    WN=[o['name'] for o in ALL if o['el'][0]>230 and o['el'][0]*(1-o['el'][1])>30 and o['arc']>200 and o['name'] not in B19]
    Q=light(B19,WN,21,bf=Time('2018-07-01').jd); print('WIDER N=%d BF1 %.3g BF2 %.3g'%(len(WN),10**(lme(Q[4].sum(0))/Lg),10**(lme(Q[5].sum(0))/Lg)),summary(*Q[:3],0)); hi=[i for i,x in enumerate(WN) if BY[x]['el'][0]*(1-BY[x]['el'][1])>42]; lo=[i for i in range(len(WN)) if i not in hi]
    print(' of these q>42 (%d): BF1 %.3g BF2 %.3g ; 30<q<42 (%d): BF1 %.3g BF2 %.3g'%(len(hi),10**(lme(Q[4][hi].sum(0))/Lg),10**(lme(Q[5][hi].sum(0))/Lg),len(lo),10**(lme(Q[4][lo].sum(0))/Lg),10**(lme(Q[5][lo].sum(0))/Lg)))
    SA=[o['name'] for o in ALL if 150<o['el'][0]<1000 and o['el'][0]*(1-o['el'][1])>42 and o['arc']<=200 and o['name'][:4]=='2026']; Q=light(OLD,SA,22)
    print('SHORT ARCS (no weight) N=%d BF1 %.3g BF2 %.3g'%(len(SA),10**(lme(Q[4].sum(0))/Lg),10**(lme(Q[5].sum(0))/Lg))); 
    for x,a,b in zip(SA,Q[4],Q[5]): v,O=real(BY[x]); print('  ',x,'a=%.0f q=%.1f arc=%d varpi %d node %d BF1 %.2f BF2 %.2f'%(BY[x]['el'][0],BY[x]['el'][0]*(1-BY[x]['el'][1]),BY[x]['arc'],np.degrees(v[0]),np.degrees(O[0]),10**(lme(a)/Lg),10**(lme(b)/Lg)))
    print('ADDED window 7 to 118 deg:'); W=lambda v: (np.degrees(wr(v))>7)&(np.degrees(wr(v))<118); Q=light(OLD,NEW,23)
    k=[bool(W(real(BY[x])[0][0])) for x in NEW]; p=[W(c[0]).mean() for c in Q[6]]; ko=[bool(W(real(BY[x])[0][0])) for x in OLD]; print('  old %d of 11, new %d of 8, by discovery alone expected %.2f; a side with the old share (beta 11,2) gives <=1 of 8 with chance %.1e'%(sum(ko),sum(k),sum(p),np.mean(binom.cdf(sum(k),8,beta.rvs(sum(ko)+1,12-sum(ko),size=200000,random_state=1)))))
    # ADDED share of the new objects that can belong to the published cluster (rest random), and weakest allowed concentration
    r=np.exp(Q[5]); cs=np.arange(0,1.001,.01); L=np.array([np.prod(c*r+1-c,axis=0).mean() for c in cs]); post=np.cumsum(L)/L.sum(); print('ADDED share in the cluster: best %.2f, below %.2f (90 percent) %.2f (95 percent); L(1)/L(best) %.4f'%(cs[L.argmax()],cs[np.searchsorted(post,.9)],cs[np.searchsorted(post,.95)],L[-1]/L.max()))
    r=np.exp(Q[4]); L=np.array([np.prod(c*r+1-c,axis=0).mean() for c in cs]); post=np.cumsum(L)/L.sum(); print('  the same with statistic 1: best %.2f below %.2f (95 percent)'%(cs[L.argmax()],cs[np.searchsorted(post,.95)]))
    for kk in (.25,.5,.75,1,1.5,2,3):
        t=np.array([[D2(67.),kk,D2(97.),kk*.85]]); z=[]
        for x,c in zip(NEW,Q[6]): v,O=real(BY[x]); z.append(lf(t,v[:1],O[:1],c[2])[0,0]-np.log(np.exp(lf(t,c[0],c[1],c[2])).mean()))
        print('  fixed strength k=%.2f, frozen direction: BF2 of the 8 new = %.3f'%(kk,np.exp(sum(z))))
    # ADDED orbit errors: a moved by 1 sigma for the three loose orbits at fixed q, place and distance
    import copy
    for sg in (-1,1):
        kp={}
        for x in ('2021 DK18','2025 LS2','2018 VM35'):
            o=BY[x]; kp[x]=copy.deepcopy(o); a,e,i,O,w,M,ep=o['el']; q=a*(1-e); a2=a+sg*o['sa']; e2=1-q/a2; f2=np.sign(o['f'])*np.arccos(np.clip((a2*(1-e2**2)/o['rb']-1)/e2,-1,1)); o['el']=[a2,e2,i,O,w+o['f']-f2,M,ep]; o['f']=float(f2)
        Z=light(OLD,NEW,24); print('ADDED a of DK18, LS2, VM35 %+d sigma: BF1 %.3g BF2 %.3g'%(sg,10**(lme(Z[4].sum(0))/Lg),10**(lme(Z[5].sum(0))/Lg)))
        for x in kp: BY[x].update(kp[x])
