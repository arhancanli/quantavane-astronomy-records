"""Key B alone and keys A and B together; mocks with planted rings (K3). usage: rings_joint.py [ids set to B=1 ...]"""
import sys,os,glob; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,ringfit as F,ringlib as R,rings_keyA as A
OUT=os.environ.get('S2','data/s2'); off=set(sys.argv[1:]); Z={os.path.basename(f)[:-4]:dict(np.load(f,allow_pickle=True)) for f in glob.glob(OUT+'/*.npz')}; T=pd.read_csv('data/targets.csv').set_index('id'); W=F.WG; nz=len(Z); Z={i:z for i,z in Z.items() if float(z['sn'])>=20 and float(z['chi0'])<float(z.get('flat',1e99))}; print('planets fitted',nz,'usable (S/N>=20 after the noise factor)',len(Z)); wq=W.sum(1)
lk=lambda d: np.exp(-.5*np.clip(d,-600,9.)); qv=lambda d: (W*lk(d)).sum(1)/wq; ff=np.linspace(0,1,2001)
def post(B): l=np.log(1-ff[:,None]+ff[:,None]*np.asarray(B)[None,:]).sum(1); p=np.exp(l-l.max()); c=np.cumsum(p)/p.sum(); return [float(np.interp(x,c,ff)) for x in (.5,.95)]
cool=[i for i in Z if Z[i]['kind']=='cool']; hot=[i for i in Z if Z[i]['kind']=='hot']
lb={i:(0. if i in off else float(Z[i]['lnB'])) for i in Z}
hs=[i for i in hot if Z[i]['sn']*Z[i]['beta']>100]; print('hot control: used',len(hot),'S/N>100:',len(hs),'ln B>3:',sum(lb[i]>3 for i in hs),'ln B>5:',sum(lb[i]>5 for i in hs),'median ln B %.2f'%np.median([lb[i] for i in hs]),sorted([round(lb[i],1) for i in hs])[-6:])
print('cool: used',len(cool),'S/N>100:',sum(Z[i]['sn']*Z[i]['beta']>100 for i in cool),'informative (ln B<-1):',sum(lb[i]<-1 for i in cool),'ln B>5:',[(i,round(lb[i],1)) for i in cool if lb[i]>5],'3-5:',[(i,round(lb[i],1)) for i in cool if 3<lb[i]<=5])
nul=np.concatenate([Z[i]['lnBnull'] for i in cool if len(Z[i]['lnBnull'])]); print('quiet stretches',len(nul),'ln B>3: %d'%(nul>3).sum(),'>5: %d'%(nul>5).sum(),'planted rings ln B>5: %d of %d'%(sum(Z[i]['lnBinj']>5 for i in cool),sum(Z[i]['lnBinj']==Z[i]['lnBinj'] for i in cool)))
B=np.exp([lb[i] for i in cool]); print('KEY B alone: median %.3f, 95%% upper %.3f'%tuple(post(B)))
exc=np.array([[ (W*(Z[i]['d']>9)).sum(), (W*(Z[i]['ref']>9)).sum()] for i in cool]); print('share of directions excluded at 3 sigma, sum over planets: real %.1f, expected %.1f of %d'%(exc[:,0].sum(),exc[:,1].sum(),len(cool)))
import ringfit; W6=ringfit.weights(QS=np.linspace(1/12,11/12,6),nd=6)
for k,ro in enumerate((1.5,1.75,2.0,2.27,2.7,3.2)): b=[(1. if i in off else (W6*lk(Z[i]['dsize'][k])).sum()) for i in cool]; print('  B alone, opaque ring to %.2f: median %.3f 95%% upper %.3f'%(ro,*post(b)))
# together
e=A.sample(); e['idx']=e.index; m={int(T.at[i,'eu']):i for i in cool if i in T.index and T.at[i,'eu']==T.at[i,'eu'] and T.at[i,'eu']>=0}; ida=[m.get(int(x)) for x in e.idx]; LQ=np.array([qv(Z[i]['d']) if i and i not in off else np.ones(len(wq)) for i in ida]); inA={i for i in ida if i}; ex=[i for i in cool if i not in inA]; extra=[np.exp(lb[i]) for i in ex]
y=np.log(e.radius.values); se=e.sr_.values; X=A.design(e); sh=A.loga(R.SATURN); print('planets in A',len(e),'of these with B',len(inA),'only in B',len(ex),'all',len(e)+len(ex))
o=A.mcmc(y,X,se,sh,wq); A.show(o,'A alone'); oj=A.mcmc(y,X,se,sh,wq,LB=LQ,extra=extra,n=40000); A.show(oj,'A AND B TOGETHER (main number)'); p_=np.exp((lambda l: l-l.max())(np.log(1-ff[:,None]+ff[:,None]*B[None,:]).sum(1))); np.savez(os.environ.get('POST','data/post.npz'),fA=o[:,0],fJ=oj[:,0],oj=oj,fB=np.random.default_rng(0).choice(ff,20000,p=p_/p_.sum())); A.show(A.mcmc(y,X,se,sh,wq,LB=LQ,extra=extra,t4=True),'together, long tails')
BA,z=A.bvals(e,oj,sh,wq); tab=pd.DataFrame(dict(name=e.name,id=ida,R=e.radius,M=e.mass,P=e.orbital_period,z=z,lnBA=np.log(BA))); tab['lnBB']=[lb[i] if i else np.nan for i in ida]; tab.sort_values('lnBA',ascending=False).to_csv('data/tableA.csv',index=False)
rows=[dict(id=i,name=T.at[i,'pl_name'],P=T.at[i,'pl_orbper'],R=T.at[i,'R'],n=int(Z[i]['n']),sn=float(Z[i]['sn']),beta=float(Z[i]['beta']),lnB=float(Z[i]['lnB']),maxnull=float(np.max(Z[i]['lnBnull'])) if len(Z[i]['lnBnull']) else np.nan,excluded=float((W*(Z[i]['d']>9)).sum()),dmin=float(Z[i]['d'].min()),half=np.round(Z[i].get('half',[np.nan]),1).tolist()) for i in cool]; pd.DataFrame(rows).sort_values('lnB',ascending=False).to_csv('data/tableB.csv',index=False)
if '--nomock' in os.environ.get('RJ',''): sys.exit()
c=np.median(oj[:,2:],0); s=np.exp(np.median(oj[:,1])); rng=np.random.default_rng(11); inj=[i for i in cool if Z[i]['lnBinj']==Z[i]['lnBinj'] and len(Z[i]['lnBnull'])]; J=set(inj)
for f in (0,.2,.5):
    uB=[];uJ=[];mB=[];mJ=[]
    for t in range(200):
        r=rng.random(len(inj))<f; b=[np.exp(float(Z[i]['lnBinj']) if a else float(rng.choice(Z[i]['lnBnull']))) for i,a in zip(inj,r)]; h=post(b); uB.append(h[1]); mB.append(h[0]); R_=dict(zip(inj,r))
        if t<40:
            yy=X@c+np.hypot(s,se)*rng.normal(size=len(y)); L=np.ones((len(y),len(wq)))
            for k,i in enumerate(ida):
                if i in J:
                    if R_[i]: q=float(Z[i]['inj_g'][2]); L[k]=qv(Z[i]['dinj'])
                    else: L[k]=qv(Z[i]['null'][rng.integers(len(Z[i]['null']))]); continue
                elif rng.random()<f: q=F.QS[rng.choice(len(wq),p=wq)]+rng.uniform(-.05,.05)
                else: continue
                yy[k]+=np.interp(q,F.QS,sh)
            exm=[np.exp(float(Z[i]['lnBinj']) if R_[i] else float(rng.choice(Z[i]['lnBnull']))) for i in ex if i in J]; g=A.mcmc(yy,X,se,sh,wq,LB=L,extra=exm,n=7000,seed=t)[:,0]; uJ.append(np.percentile(g,95)); mJ.append(np.median(g))
    print('K3 f=%.1f  B alone: limit above truth %.3f, median of medians %.3f, median limit %.3f | together: %.3f, %.3f, %.3f'%(f,np.mean(np.array(uB)>=f),np.median(mB),np.median(uB),np.mean(np.array(uJ)>=f),np.median(mJ),np.median(uJ)),flush=True)
print('RESULT joint done')
