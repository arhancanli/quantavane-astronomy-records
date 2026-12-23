"""Everything of c.py and d.py that is quoted in the paper, for the SEVEN bodies published after 20 August 2021 (c.py and d.py used eight, with 2018 VM35).
Run in the folder third_program after b.py: python code/seven.py          writes data/seven.json (needs under 700 MB, one to three minutes)
The part with the pictures of computed planets needs two page images made with pdfpage.swift, which are not ours to give away:
page 5 of arXiv:2108.09868v2 as data/bb21_p5.png and page 8 of arXiv:2410.18170v2 as data/sct_p8.png, both at scale 4. Without them that part is skipped."""
import json,os,sys,functools
print=functools.partial(print,flush=True); exec(open('code/b.py').read().split("if __name__")[0])
from scipy.special import i0; from scipy.ndimage import gaussian_filter1d
OUT={}; J=lambda x:float(1/x); S7=[n for n in NEW if n!='2018 VM35']; X3=['2026 BT17','2026 DE92','2026 HZ21']; R5=['2026 EW147','2026 EZ127','2026 FA47','2026 HP19','2026 HR22']; z=np.load('data/b_state.npz')
fo='../results/orbit_fit.json'
if os.path.exists(fo): # orbits of the three with second seasons in public deposits, from our own fit
    for n,o in json.load(open(fo)).items(): B[n].update(a=o['a'][0],e=o['e'][0],i=D(o['i'][0]),vp=D(o['varpi'][0]),om=D(o['node'][0])); b=B[n]; b['u']=np.arctan2(np.sin(b['b'])/np.sin(b['i']),np.cos(b['l']-b['om'])*np.cos(b['b'])); b['f']=(b['u']-(b['vp']-b['om'])+np.pi)%(2*np.pi)-np.pi
    print('orbits of our own fit used for',X3)
r30=rr>30; since=jd>Time('2016-01-01').jd; old=jd<J21; c80=(rr>30)&(rr<80); AL=OLD+NEW+['2014 WB556']+X3+R5; T={n:throw(B[n],200000) for n in AL}
near=lambda n: c80&(np.abs(jd-B[n]['jd'])<1.5*365.25)
HO={l:{n:hist(T[n],Cov(r30&old,l)) for n in OLD} for l in (0,1)}; KS=[('raw_all',0,lambda n:r30),('lat_all',1,lambda n:r30),('lat_since2016',1,lambda n:c80&since),('lat_near',1,near),('lat_since2021',1,lambda n:c80&(jd>Time('2021-01-01').jd))]
HN={k:{n:hist(T[n],Cov(f(n),l)) for n in AL[11:]} for k,l,f in KS}; inn=(BC>D(7.))&(BC<D(118.6))
# --- factors for seven and for ten (seven and the three), number on the 2021 side
for k,l,f in KS:
    L={n:L2(B[n],HN[k][n]) for n in S7+X3}; P=z['P%d'%l]; e=[]
    for n in S7+X3: g=HN[k][n].sum(1); q=g*np.exp(1.8*np.cos(BC-D(62.))); e.append((g[inn].sum(),q[inn].sum()/q.sum()))
    e=np.array(e); u=np.array([n!='2021 DK18' for n in S7+X3]); OUT[k]=dict(seven=J(bf(P,[L[n] for n in S7])),ten=J(bf(P,[L[n] for n in S7+X3])),ten_without_HZ21=J(bf(P,[L[n] for n in S7+X3 if n!='2026 HZ21'])),seven_without_DK18=J(bf(P,[L[n] for n in S7 if n!='2021 DK18'])),ten_without_DK18=J(bf(P,[L[n] for n in S7+X3 if n!='2021 DK18'])),per_body_chance=[float(x) for x in e[:7,0]],per_body_cluster=[float(x) for x in e[:7,1]],chance7=float(e[:7,0].sum()),cluster7=float(e[:7,1].sum()),few7_chance=float(pb(e[:7,0])[:2].sum()),few7_cluster=float(pb(e[:7,1])[:2].sum()),chance10=float(e[:,0].sum()),cluster10=float(e[:,1].sum()),few10_chance=float(pb(e[:,0])[:2].sum()),few10_cluster=float(pb(e[:,1])[:2].sum()),singles={n:float(bf(P,[L[n]])) for n in S7+X3},leave_out={n:J(bf(P,[L[m] for m in S7 if m!=n])) for n in S7}); print(k,json.dumps({a:(round(b,3) if isinstance(b,float) else [round(x,2) for x in b] if isinstance(b,list) else {i:round(j,2) for i,j in b.items()}) for a,b in OUT[k].items()}))
C={n:L1(B[n]) for n in S7+X3}; OUT['place_given']=dict(seven=J(bf(z['P0'],[C[n] for n in S7])),ten=J(bf(z['P0'],[C[n] for n in S7+X3])),seven_free=J(bf(z['c4'],[C[n] for n in S7])),ten_free=J(bf(z['c4'],[C[n] for n in S7+X3]))); print('place given',OUT['place_given'])
# --- the eight Rubin bodies of early 2026: how many on the 2021 side by chance and with the cluster, places looked at within 1.5 years
e=[]; 
for n in X3+R5: g=HN['lat_near'][n].sum(1); q=g*np.exp(1.8*np.cos(BC-D(62.))); e.append((g[inn].sum(),q[inn].sum()/q.sum()))
e=np.array(e); OUT['rubin8']=dict(chance=float(e[:,0].sum()),cluster=float(e[:,1].sum()),none_chance=float(pb(e[:,0])[0]),none_cluster=float(pb(e[:,1])[0]),on_side=int(sum(D(7.)<wr(B[n]['vp'])<D(118.6) for n in X3+R5)),varpi={n:float(np.degrees(B[n]['vp'])) for n in X3+R5}); print('Rubin eight',OUT['rubin8'])
# --- surveys drawn again (half months), for the seven and the ten
ub=np.unique(blk[c80&since]); d7=[]; d10=[]
for _ in range(80):
    w=np.zeros(int(blk.max())+1); np.add.at(w,ub[rng.integers(0,len(ub),len(ub))].astype(int),1); w=w[blk.astype(int)]; cv=Cov(c80&since&(w>0),1,w); l=[L2(B[n],hist(T[n],cv)) for n in S7+X3]; d7.append(J(bf(z['P1'],l[:7]))); d10.append(J(bf(z['P1'],l)))
OUT['drawn_again']=dict(seven=[float(x) for x in np.percentile(d7,[5,50,95])],ten=[float(x) for x in np.percentile(d10,[5,50,95])]); print('surveys drawn again',OUT['drawn_again'])
# --- the test of the 2021 paper
def four4(e,i,v,o): s=np.sqrt(1-e*e); x=np.sqrt(2*(1-s)); p=np.sqrt(2*s*(1-np.cos(i))); return np.array([x*np.cos(v),x*np.sin(v),p*np.cos(o),p*np.sin(o)])
def sim(S,H,nm=100000):
    t=np.zeros((nm,4))
    for n in S: h=H[n]; j=np.searchsorted(np.cumsum(h.ravel()),rng.random(nm)*h.sum()); a,b=np.divmod(np.minimum(j,h.size-1),NBIN); t+=four4(B[n]['e'],B[n]['i'],BC[a],BC[b]).T
    return t/len(S)
W='2014 WB556'
for k,l in (('raw_all',0),('lat_all',1),('lat_since2016',1)):
    H=dict(HO[l]); H.update(HN[k]); o={}
    for nm,S in (('old11',OLD),('seven',S7),('all18',OLD+S7),('all19',OLD+NEW),('all20',OLD+NEW+[W]),('ten',S7+X3),('all21',OLD+S7+X3)): t=sim(S,H); m=t.mean(0); ob=np.mean([four4(B[n]['e'],B[n]['i'],B[n]['vp'],B[n]['om']) for n in S],0); o[nm]=float((np.linalg.norm(t-m,axis=1)>=np.linalg.norm(ob-m)).mean())
    OUT['test2021_'+k]=o; print('2021 test',k,{a:round(b,4) for a,b in o.items()}); c=sum(L2(B[n],HO[l][n]) for n in OLD); s7=sum(L2(B[n],HN[k][n]) for n in S7); s3=sum(L2(B[n],HN[k][n]) for n in X3); t2=2*np.log(len(TH)); OUT['free_cluster_'+k]=dict(old11=float(np.exp(lse(c)-t2)),all18=float(np.exp(lse(c+s7)-t2)),all21=float(np.exp(lse(c+s7+s3)-t2))); print('evidence for a cluster of free direction',k,OUT['free_cluster_'+k])
# --- cluster and strays; share of bodies that may belong to a cluster as published
fs=np.linspace(0,1,21); ks=np.array([.5,1,1.5,2,3,4,6,8,12.]); mm=D(np.arange(0,360,10.)); dn=np.array([[np.exp(k*np.cos(BC-m))/i0(k) for k in ks] for m in mm])
def mix(n,H): h=H.sum(1); Z=dn@h; r=np.exp(ks[None]*np.cos(B[n]['vp']-mm[:,None]))/i0(ks)[None]; return np.log((fs*r[...,None]+1-fs)/(fs*Z[...,None]+1-fs))
for k,l in (('raw_all',0),('lat_all',1),('lat_since2016',1)):
    P=sum(mix(n,HO[l][n]) for n in OLD); P-=lse(P); L={n:mix(n,HN[k][n]) for n in S7+X3}; OUT['strays_'+k]={'seven':J(np.exp(lse(P+sum(L[n] for n in S7)))),'ten':J(np.exp(lse(P+sum(L.values()))))}
    p=np.exp(z['P%d'%l]).ravel(); q=rng.choice(p.size,3000,p=p/p.sum()); a,c=np.unravel_index(q,(len(TH),len(TH))); f=np.linspace(0,1,101)
    for nm,S in (('seven',S7),('ten',S7+X3)):
        lf=np.zeros((3000,101))
        for n in S:
            H=HN[k][n]; sg=np.sin(B[n]['i'])/S16; A=np.exp(TH[a,1:]*np.cos(BC-TH[a,:1]))/i0(TH[a,1:]); Cc=np.exp(sg*TH[c,1:]*np.cos(BC-TH[c,:1]))/i0(sg*TH[c,1:]); Zz=np.einsum('ti,ij,tj->t',A,H,Cc); rl=np.exp(TH[a,1]*np.cos(B[n]['vp']-TH[a,0])+sg*TH[c,1]*np.cos(B[n]['om']-TH[c,0]))/i0(TH[a,1])/i0(sg*TH[c,1]); lf+=np.log((f*rl[:,None]+1-f)/(f*Zz[:,None]+1-f))
        w=np.exp(lf).mean(0); OUT['strays_'+k]['share95_'+nm]=float(f[np.searchsorted(np.cumsum(w)/w.sum(),.95)]); OUT['strays_'+k]['best_'+nm]=float(f[w.argmax()])
    print('strays',k,OUT['strays_'+k])
# --- where the surveys looked (ordinary bodies, within 20 deg of the ecliptic, corrected for latitude), steps of 30 deg
for nm,m in (('before Aug 2021',r30&old),('since 2016',c80&since),('since 2021',c80&(jd>Time('2021-01-01').jd))):
    k=m&(np.abs(bet)<D(20)); h=np.histogram(np.degrees(wr(lam[k])),np.arange(0,361,30),weights=1/np.interp(np.abs(np.degrees(bet[k])),np.arange(1.5,91,3),dens))[0]; h=h/h.sum(); OUT['effort '+nm]=dict(n=int(k.sum()),share=[float(x) for x in h],toward_2021_side=float(h[:4].sum())); print('effort',nm,int(k.sum()),np.round(h,3),'0 to 120 deg: %.3f'%h[:4].sum())
json.dump(OUT,open('data/seven.json','w'),indent=1)
# --- published pictures of computed planets (part 5 of c.py, with the seven)
if os.path.exists('data/bb21_p5.png') and os.path.exists('data/sct_p8.png'):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.image as mi
    src=open('code/c.py').read(); exec(src[src.index('def lut('):src.index("print('--- published pictures")]); OUT['pictures']={}
    for nm,mp in M.items():
        def ll(n,H,fl=.1): y=prof(mp,B[n]['a'],fl); h=H.sum(1); at=lambda ang: np.interp(np.degrees(wr(ang)),fine,y,period=360); return np.log(at(B[n]['vp']-GP)/(at(np.subtract.outer(BC,GP))*h[:,None]).sum(0))
        lp=sum(ll(n,HO[1][n]) for n in OLD); eo=float(np.exp(lse(lp)-np.log(len(GP)))); lp=lp-lse(lp); o=dict(old=eo,planet=float(np.degrees(GP[lp.argmax()])))
        for k in ('lat_all','lat_since2016'): l7=sum(ll(n,HN[k][n]) for n in S7); l3=sum(ll(n,HN[k][n]) for n in X3); o[k]=J(np.exp(lse(lp+l7))); o[k+'_ten']=J(np.exp(lse(lp+l7+l3)))
        m0=lp.argmax()
        for k in ('lat_all','lat_since2016'):
            tot=np.zeros(20000); obs=0
            for n in S7: y=prof(mp,B[n]['a'],.1); h=HN[k][n].sum(1); yb_=np.interp(np.degrees(wr(BC-GP[m0])),fine,y,period=360); pm=h*yb_; Z=pm.sum(); pm/=Z; tot+=np.log(yb_[rng.choice(NBIN,20000,p=pm)]/Z); obs+=np.log(np.interp(np.degrees(wr(B[n]['vp']-GP[m0])),fine,y,period=360)/Z)
            o['as_bad_'+k]=float((tot<=obs).mean())
        OUT['pictures'][nm]=o; print(nm,{a:round(b,4) for a,b in o.items()})
    json.dump(OUT,open('data/seven.json','w'),indent=1)
print('RESULT sec %.0f'%(time.time()-t0))
