import sys,functools; print=functools.partial(print,flush=True); exec(open('code/b.py').read().split("if __name__")[0])
r30=rr>30; since=jd>Time('2016-01-01').jd; old=jd<J21; c80=(rr>30)&(rr<80); T={n:throw(B[n],200000) for n in OLD+NEW+['2014 WB556']}
z=np.load('data/b_state.npz')
def four4(e,i,v,o): s=np.sqrt(1-e*e); x=np.sqrt(2*(1-s)); p=np.sqrt(2*s*(1-np.cos(i))); return np.array([x*np.cos(v),x*np.sin(v),p*np.cos(o),p*np.sin(o)])
def sim(S,H,nm=100000,th=None):
    t=np.zeros((nm,4))
    for n in S:
        h=H[n].copy()
        if th is not None: s=np.sin(B[n]['i'])/S16; h=h*np.exp(th[1]*np.cos(BC-th[0]))[:,None]*np.exp(s*th[3]*np.cos(BC-th[2]))[None]
        j=np.searchsorted(np.cumsum(h.ravel()),rng.random(nm)*h.sum()); a,b=np.divmod(np.minimum(j,h.size-1),NBIN); t+=four4(B[n]['e'],B[n]['i'],BC[a],BC[b]).T
    return t/len(S)
print('THE 2021 TEST (mean of the four coordinates, distance from the mean expected by discovery alone), inclinations held')
for lab,ro,rn,lat in (('raw, all finds',r30&old,r30,0),('lat-corr, all finds',r30&old,r30,1),('lat-corr, new: since 2016',r30&old,c80&since,1)):
    H={n:hist(T[n],Cov(ro,lat)) for n in OLD}; H.update({n:hist(T[n],Cov(rn,lat)) for n in NEW+['2014 WB556']}); out=[]
    for nm,S in (('11 old',OLD),('8 new',NEW),('7 published later',[n for n in NEW if '35' not in n]),('9 not in table',NEW+['2014 WB556']),('all 19',OLD+NEW),('all 20',OLD+NEW+['2014 WB556'])):
        t=sim(S,H); mu_=t.mean(0); ob=np.mean([four4(B[n]['e'],B[n]['i'],B[n]['vp'],B[n]['om']) for n in S],0); d=np.linalg.norm(ob-mu_); p=(np.linalg.norm(t-mu_,axis=1)>=d).mean(); x=''
        if nm=='8 new': 
            q=sim(NEW,H,th=(D(62.),1.8,D(99.),1.45)); dq=np.linalg.norm(q-mu_,axis=1); crit=np.quantile(np.linalg.norm(t-mu_,axis=1),.95); x=' [with the published cluster this test would give below 5 percent in %.2f of cases, and a mean as close to chance as the real one in %.4f]'%((dq>crit).mean(),(dq<=d).mean())
        out.append('%s %.4f%s'%(nm,p,x))
    print(lab,'|',' | '.join(out))
# window: how much hangs on its printed edges
g=lambda n,lo,hi:((np.degrees(B[n]['vp'])-lo)%360)<=((hi-lo)%360)
for w in (0,10,17,22,30,45):
    lo,hi=7.4-w,118.3+w; m=((np.degrees(BC)-lo)%360)<=(hi-lo); H={n:hist(T[n],Cov(r30,1)) for n in NEW}; e=[H[n].sum(1)[m].sum() for n in NEW]; e1=[]
    for n in NEW: q=H[n].sum(1)*np.exp(1.8*np.cos(BC-D(62.))); e1.append(q[m].sum()/q.sum())
    k=sum(g(n,lo,hi) for n in NEW); print('window widened by %2d deg on both sides: old %d of 11, new %d of 8; discovery alone %.1f, published cluster %.1f; chance of so few with the cluster %.4f'%(w,sum(g(n,lo,hi) for n in OLD),k,sum(e),sum(e1),pb(e1)[:k+1].sum()))
print('mean poles (x,y of sin i): old',np.round(np.mean([np.sin(B[n]['i'])*np.array([np.cos(B[n]['om']),np.sin(B[n]['om'])]) for n in OLD],0),3),'new',np.round(np.mean([np.sin(B[n]['i'])*np.array([np.cos(B[n]['om']),np.sin(B[n]['om'])]) for n in NEW],0),3))
po=np.array([np.sin(B[n]['i'])*np.array([np.cos(B[n]['om']),np.sin(B[n]['om'])]) for n in OLD+NEW]); d0=np.linalg.norm(po[:11].mean(0)-po[11:].mean(0)); c=[]
for _ in range(20000): k=rng.permutation(19); c.append(np.linalg.norm(po[k[:11]].mean(0)-po[k[11:]].mean(0)))
print('poles, labels exchanged: difference %.3f, chance %.3f'%(d0,(np.array(c)>=d0-1e-12).mean()))
# where did the search look: share of effort per 60 deg of longitude, ordinary bodies 30-80 au, |lat|<20
for lab,m in (('before Aug 2021',r30&old),('since 2016',c80&since),('since 2021',c80&(jd>Time('2021-01-01').jd)),('2026 only',c80&(jd>Time('2026-01-01').jd))):
    k=m&(np.abs(bet)<D(20)); h=np.histogram(np.degrees(wr(lam[k])),np.arange(0,361,60),weights=1/np.interp(np.abs(np.degrees(bet[k])),np.arange(1.5,91,3),dens))[0]; print('search effort by ecliptic longitude 0-60-120-180-240-300-360, %-16s'%lab,np.round(h/h.sum(),2),'n',int(k.sum()))
print('discovery places of the new:',{n[2:]:round(np.degrees(B[n]['l'])%360) for n in NEW},'true anomaly',{n[2:]:round(np.degrees(B[n]['f'])) for n in NEW})
