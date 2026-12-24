"""Third program, part 2. Real pointings over the simulated objects: finds by size, reach for interstellar objects, closure of the second program's
method, causes of the mismatch. argv: folder of the second program, own folder"""
import sys,json,os,time,numpy as np; B2,W=sys.argv[1],sys.argv[2]; sys.argv=['x',B2]; sys.path.insert(0,B2+'/code'); sys.path.insert(0,W+'/code')
import ref_fit as F, iso_cover_get as G; from scipy.optimize import brentq; N=F.N; t0=time.time(); rng=np.random.default_rng(12)
# ---------- pointings
P=G.grid(); PD=np.array([p[1] for p in P]); decs=np.arange(-85,86,10.); st=np.array([np.nonzero(PD==d)[0][0] for d in decs]); nr=np.array([(PD==d).sum() for d in decs]); off=np.array([.5*((int(d)//10)%2) for d in decs])
def near(ra,dec): k=np.clip(np.round((dec+85)/10),0,17).astype(int); return st[k]+np.round(ra*nr[k]/360-off[k]).astype(int)%nr[k]
SH=[0,0,.2,.4,0,0]; n=np.zeros((len(P),365,6),'i2'); L=np.full((len(P),365,6),np.nan,'f4'); miss=[]
for i in range(len(P)):
    f=W+'/data/cover/%03d.json'%i
    if not os.path.exists(f): miss.append(i); continue
    q=json.load(open(f))
    if not q: continue
    s=np.array([x[0] for x in q]); t=np.array([x[1] for x in q])-59945; lim=np.array([np.nan if x[2] is None else x[2]+(.33 if x[3]=='o' else -.05) for x in q]); d=np.floor(t+np.array(SH)[s]).astype(int)
    for a in range(6):
        for dd in np.unique(d[s==a]):
            if 0<=dd<365: k=(s==a)&(d==dd); n[i,dd,a]=k.sum(); L[i,dd,a]=np.nanmedian(lim[k]) if a<4 and np.isfinite(lim[k]).any() else np.nan
age=((2459945.5+np.arange(365)+.4-2460317.98)/29.530588)%1; ab=(age*15).astype(int)
A=np.where(n[:,:,:4]>=3,L[:,:,:4],np.nan); dark=np.isin(ab,(0,1,13,14)); ref=np.nanpercentile(np.where(dark[None,:,None],A,np.nan),75,axis=1); moon=np.array([np.nanmedian(ref-A[:,ab==b].transpose(0,2,1).reshape(-1,(ab==b).sum()).reshape(len(P),4,-1).transpose(2,0,1)) for b in range(15)]); moon=np.maximum(moon-moon[[0,14]].mean(),0)
for a,l in ((4,21.3),(5,19.6)): L[:,:,a]=np.where(n[:,:,a]>0,l-moon[ab][None,:],np.nan)
w=np.cos(np.radians(PD)); w=w/w.sum(); print('positions missing',len(miss),'| nights with 3 or more exposures at a position, sky mean:',dict(zip(G.SRC,np.round(((n>=3).sum(1)*w[:,None]).sum(0),1))),'| median limit (V)',np.round(np.nanmedian(np.where(n>=3,L,np.nan),axis=(0,1)),2)); print('loss with Moon age (15 bins from new)',np.round(moon,2),flush=True)
def trail(om,s): x=om*30/s/24; return 1.25*np.log10(1+.67*x*x/(1+1.16*x))
SEE=[4,4,4,4,2,3]
def night(X,J,nobj,srcs):
    "chance of a tracklet (3 or more detections) in the night, over the units srcs together"
    k=near(X[:,2],X[:,3]); d=X[:,4].astype(int); dV=(rng2.normal(0,.3,nobj)[J]+rng2.normal(0,.15,len(J))); q=np.ones(len(J))
    for a in srcs:
        m=n[k,d,a]; g=m>=3
        if not g.any(): continue
        p=.9/(1+np.exp(np.clip((X[g,0]+dV[g]+trail(X[g,1],SEE[a])-L[k[g],d[g],a])/.2,-50,50))); p=np.nan_to_num(p); mm=np.minimum(m[g],12).astype(float); q[g]*=(1-p)**mm+mm*p*(1-p)**(mm-1)+mm*(mm-1)/2*p*p*(1-p)**(mm-2)
    return 1-np.clip(q,0,1)
SV=dict(ATLAS=(0,1,2,3),Catalina=(4,5))
def cum(J,D,x):
    "sum of x of the same object on earlier rows"
    o=np.lexsort((D,J)); y=x[o]; cs=np.cumsum(y); j=J[o]; first=np.r_[True,j[1:]!=j[:-1]]; base=np.maximum.accumulate(np.where(first,cs-y,-1)); out=np.empty_like(y); out[o]=cs-y-base; return out
# ---------- near-Earth population: chance to be found by anybody from the second program's tables, scaled so that every size gets its real finds of 2023
b=F.bins; W0=F.weights(None); h0=F.fit(b[4:],W0,40); WW=F.weights(h0); sets={'19-22':b[1:4],'20-23':b[2:5],'21-24':b[3:6],'22-25':b[4:7],'22-28':b[4:]}
def mono(h):
    a=h[0].reshape(N.nv,N.no).copy()
    for v in range(N.nv-2,-1,-1): a[v]=np.maximum(a[v],a[v+1])
    return a.ravel(),h[1],h[2]
HT={k:mono(F.fit(u,WW,40)) for k,u in sets.items()}; own={17:'19-22',19:'19-22',20:'20-23',21:'20-23',22:'21-24',23:'22-25',24:'22-25',25:'22-28',26:'22-28',27:'22-28'}; print('tables of the second program fitted, %.0f s'%(time.time()-t0),flush=True)
xh=lambda h,C:(lambda s:h[0][s[0]]*h[1][s[1]]*h[2][s[2]])(F.split(C)); DB={}; real23={}; BE=[np.arange(0,151,10.),np.arange(0,41,5.),np.arange(-.5,.901,.04),np.arange(0,.401,.04)]; T=np.load(W+'/data/belt.npz')['T']
def belt(X):
    ft=(np.abs(X[:,5]),np.abs(X[:,6]),X[:,7],np.abs(X[:,8])); ii=[np.searchsorted(E,v,side='right')-1 for E,v in zip(BE,ft)]; g=np.all([(i>=0)&(i<len(E)-1) for i,E in zip(ii,BE)],0); mb=np.zeros(len(X),bool); mb[g]=T[tuple(i[g] for i in ii)]; return mb
for lo,hi in b:
    z=np.load(W+'/data/n_%g.npz'%lo); J,D,C,X,m=z['J'].astype(int),z['D'].astype(int),z['C'].astype(int),z['X'].astype('f8'),int(z['n']); k=(F.HH>=lo)&(F.HH<hi); real23[lo]=(k&(F.Y==2023)).sum(); DB[lo]=dict(J=J,D=D,C=C,m=m,pop=F.POP(hi)-F.POP(lo),X=X.astype('f4') ,mb=belt(X),k25=(k&(F.Y<2025)).sum(),k23=(k&(F.Y<2023)).sum())
    if lo<22: zz=np.load(W+'/data/h_%g.npz'%lo); DB[lo]['h']=(zz['J'].astype(int),zz['C'].astype(int))
def setw(HT,yr):
    "chance that a simulated asteroid is still unknown at the start of the year: its OWN ten years before, scaled to the real unknown share"
    for lo,d in DB.items():
        unk=max(.02,1-d['k%d'%yr]/d['pop']); d['w']=np.full(d['m'],unk); h=HT[own[lo]]
        if 'h' in d: x=np.zeros(d['m']); np.add.at(x,d['h'][0],5*xh(h,d['h'][1])); f=lambda s:np.exp(-s*x).mean()-unk; d['w']=np.exp(-(brentq(f,1e-6,300) if f(300)<0 else 300)*x)
def setx(HT):
    for lo,d in DB.items(): x=xh(HT[own[lo]],d['C']); f=lambda s:(F.surv(d['J'],d['D'],s*x,d['m'])*d['w'][d['J']]).sum()*d['pop']/d['m']-real23[lo]; d['s']=brentq(f,1e-3,200) if f(200)>0 else 200; d['x']=d['s']*x
nc=F.nc
def cellfit(use,obs,extra=None,it=50):
    "obs[lo]=(cells of V and speed, elongation, declination, [main-belt flag]); extra=True adds a factor for motion like the main belt"
    a=np.full(nc[0],.02); g=np.ones(N.ne); d=np.ones(N.nd); q=np.ones(2); O=[sum(obs[lo][i] for lo in use) for i in range(4)]
    for t in range(it):
        for wh in range(4 if extra else 3):
            pr=np.zeros([nc[0],N.ne,N.nd,2][wh])
            for lo in use: v=DB[lo]; i,j,l=F.split(v['C']); mb=v['mb'].astype(int); p=F.surv(v['J'],v['D'],a[i]*g[j]*d[l]*q[mb],v['m'])*v['w'][v['J']]*v['pop']/v['m']; np.add.at(pr,(i,j,l,mb)[wh],p)
            f=np.clip((O[wh]+.05)/(pr+.05),.3,3)
            if wh==0: a=np.clip(a*f,1e-7,1.5)
            elif wh==1: g=np.clip(g*f,1e-4,5)
            elif wh==2: d=np.clip(d*f,1e-4,5)
            else: q=np.clip(q*f/f[0],1e-3,5)
    return a,g,d,q
def pred(lo,h): v=DB[lo]; i,j,l=F.split(v['C']); return float((F.surv(v['J'],v['D'],h[0][i]*h[1][j]*h[2][l]*h[3][v['mb'].astype(int)],v['m'])*v['w'][v['J']]).sum()*v['pop']/v['m'])
R=np.load(W+'/data/realx.npz'); ok,c1,ce,cd=N.cells(R['V'],R['om'],R['el'],R['dec']); mbr=belt(R['X'].astype('f8')); good=(R['good']>0)&ok; ob={}; act={}
for lo,hi in b:
    s=(R['H']>=lo)&(R['H']<hi); k=s&good; ww=s.sum()/max(1,k.sum())/F.YR; ob[lo]=[np.bincount(c1[k],minlength=nc[0])*ww,np.bincount(ce[k],minlength=N.ne)*ww,np.bincount(cd[k],minlength=N.nd)*ww,np.bincount(mbr[k].astype(int),minlength=2)*ww]; act[lo]=s.sum()/F.YR
FS={'19-22':(19,20,21),'20-23':(20,21,22),'21-24':(21,22,23),'22-25':(22,23,24),'19-26':(19,20,21,22,23,24,25),'22-28':(22,23,24,25,26,27)}
m4=lambda h:mono(h)+(h[3],)
for i in range(3): setw(HT,25); HT={k:m4(cellfit(FS[k],ob,it=40)) for k in own.values()}
setw(HT,25); W25={lo:d['w'] for lo,d in DB.items()}
print('Q3 population known before 2025, share',{lo:round(d['k25']/d['pop'],2) for lo,d in DB.items()}); print('Q3 real finds 2025-26 a year',{lo:round(v,1) for lo,v in act.items()})
print('Q3 share that moves like the main belt on the first night, real | simulated',{lo:(round(float(ob[lo][3][1]/act[lo]),3),round(float((F.surv(v['J'],v['D'],xh(HT[own[lo]],v['C']),v['m'])*v['w'][v['J']]*v['mb']).sum()/(F.surv(v['J'],v['D'],xh(HT[own[lo]],v['C']),v['m'])*v['w'][v['J']]).sum()),3)) for lo,v in DB.items()})
RF={k:cellfit(u,ob) for k,u in FS.items()}
for k,h in RF.items(): print('Q3 repaired second program, fit on H',k,'| predicted/real',{lo:round(pred(lo,h)/act[lo],2) for lo in DB},flush=True)
for k in ('22-28','20-23'): h=cellfit(FS[k],ob,True); print('Q3 with a factor for main-belt motion (%.2f), fit on H %s | predicted/real'%(h[3][1],k),{lo:round(pred(lo,h)/act[lo],2) for lo in DB},flush=True)
# orbits: do the small finds come from other orbits than the large asteroids used as templates? U = speed of encounter with the Earth in units of the Earth's own
TO=np.array([[float(x) for x in (r[1],r[2],r[3])] for r in N.rows if r[8] and float(r[8])<18.3 and r[1] and float(r[1])<.98]); UU=lambda e,a,i:np.sqrt(np.maximum(3-1/a-2*np.sqrt(a*(1-e*e))*np.cos(np.radians(i)),0)); ub=np.array([0,.2,.3,.4,.6,3]); RU={}
import re
for r in N.rows:
    q_=re.search(r'\b([12]\d{3}) [A-HJ-Y][A-Z]',r[0])
    if q_ and int(q_.group(1))>=2025 and r[8] and r[1] and float(r[1])<.98: RU.setdefault(int(np.digitize(float(r[8]),[x[0] for x in b]+[28])-1),[]).append(UU(float(r[1]),float(r[2]),float(r[3])))
OR={}
for kk in ('20-23','22-28'):
    h=m4(RF[kk]); print('Q3 orbits: table fitted on H %s, finds a year in bins of U'%kk,ub.tolist(),': predicted / real')
    for n_,lo in enumerate(DB):
        v=DB[lo]; o_=TO[np.random.default_rng(int(100*lo)).integers(0,len(TO),v['m'])]; u_=UU(o_[:,0],o_[:,1],o_[:,2]); p=F.surv(v['J'],v['D'],xh(h,v['C']),v['m'])*v['w'][v['J']]*v['pop']/v['m']; ps=np.histogram(u_[v['J']],ub,weights=p)[0]; rs=np.histogram(RU.get(n_,[]),ub)[0]/F.YR; OR[kk+'_%d'%lo]=np.stack([ps,rs]); print('Q3   H %d:'%lo,' '.join('%.1f/%.1f=%.2f'%(x,y,x/max(y,.1)) for x,y in zip(ps,rs)),'| share of the population',np.round(np.histogram(u_,ub)[0]/len(u_),3).tolist(),flush=True)
np.savez(W+'/data/orbits.npz',**OR)
RUU=np.array([UU(float(r[1]),float(r[2]),float(r[3])) for r in N.rows if (lambda q_: q_ and r[8] and int(q_.group(1))>=2025 and r[1] and r[9])(re.search(r'\b([12]\d{3}) ([A-HJ-Y])[A-Z]',r[0]))]); assert len(RUU)==len(R['H'])
obf={}; actf={}; UF=.6
for lo,hi in b:
    s=(R['H']>=lo)&(R['H']<hi)&(RUU>UF); k=s&good; ww=s.sum()/max(1,k.sum())/F.YR; obf[lo]=[np.bincount(c1[k],minlength=nc[0])*ww,np.bincount(ce[k],minlength=N.ne)*ww,np.bincount(cd[k],minlength=N.nd)*ww,np.bincount(mbr[k].astype(int),minlength=2)*ww]; actf[lo]=s.sum()/F.YR
for lo,v in DB.items(): o_=TO[np.random.default_rng(int(100*lo)).integers(0,len(TO),v['m'])]; v['fast']=UU(o_[:,0],o_[:,1],o_[:,2])>UF
def only_fast(on):
    for v in DB.values():
        if on: v['w0']=v['w']; v['w']=v['w']*v['fast']
        else: v['w']=v['w0']
only_fast(True); RFf={k:cellfit(u,obf) for k,u in FS.items()}; print('Q3 real fast finds (U > 0.6) a year',{lo:round(v,1) for lo,v in actf.items()})
for k,h in RFf.items(): print('Q3 only U > 0.6, fit on H',k,'| predicted/real',{lo:round(pred(lo,h)/actf[lo],2) for lo in DB},flush=True)
only_fast(False)
if os.environ.get('ONLYQ3'): sys.exit()
setw(HT,23); setx(HT); print('tables with repaired history, %.0f s; scale by size'%(time.time()-t0),{lo:round(d['s'],2) for lo,d in DB.items()},flush=True)
def setn(tag):
    for lo,d in DB.items():
        for sv,u in SV.items(): globals()['rng2']=np.random.default_rng(int(7*lo)); d[sv]=night(d['X'].astype('f8'),d['J'],d['m'],u)
setn('main')
cn={k:{s['name']:dict((a,v) for a,v in s['data']) for s in json.load(open(W+'/data/cneos_%s.json'%k))[1]} for k in ('all','140')}; big=lambda s,y:cn['140'][s].get(y,0); tot=lambda s,y:cn['all'][s].get(y,0)
frac=sum(v for v in real23.values())/((F.Y==2023).sum()); surveys=list(cn['all']); print('real finds 2023 by size',{k:int(v) for k,v in real23.items()},'share with H 17-28 %.2f'%frac)
def finds(sv,e,fl,fs):
    out={}
    for lo,d in DB.items(): fr=fl if lo<22 else fs; own_=-e*np.log1p(-np.minimum(d[sv],.999999)); S=np.exp(-cum(d['J'],d['D'],own_)-(1-fr)*(cum(d['J'],d['D'],d['x'])+.5*d['x'])); out[lo]=float((d['w'][d['J']]*S*(1-np.exp(-own_))).sum()*d['pop']/d['m'])
    return out
al,at=sum(big(s,2023) for s in surveys),sum(tot(s,2023) for s in surveys)
def effs(show=True,big_only=False):
    EF={}
    if show: print('Q1 finds in 2023 | survey, efficiency | by size | H<22 calculated, real | H>22 calculated, real')
    for sv in SV:
        rb,rt=big(sv,2023),tot(sv,2023); fl,fs=rb/al,(rt-rb)/(at-al); g=(lambda e:sum(v for k,v in finds(sv,e,fl,fs).items() if k<22)-rb) if big_only else (lambda e:sum(finds(sv,e,fl,fs).values())-rt*frac); e=brentq(g,.01,30) if g(30)>0 else 30.; EF[sv]=e
        if not show: continue
        o=finds(sv,e,fl,fs); B_=sum(v for k,v in o.items() if k<22); S_=sum(v for k,v in o.items() if k>=22); print('Q1 ',sv,'%.2f |'%e,{k:round(v,1) for k,v in o.items()},'| %.0f, %d | %.0f, %d'%(B_,rb,S_,rt*frac-rb),'| shares used %.2f %.2f'%(fl,fs),flush=True)
        for ee in (.5,1.): o=finds(sv,ee,fl,fs); print('Q1      at efficiency %.1f: H<22 %.0f, H>22 %.0f'%(ee,sum(v for k,v in o.items() if k<22),sum(v for k,v in o.items() if k>=22)))
    return EF
HI=[12,14,16,17,18,19,20,21,22.1,23,24,25]; IS={}
def reach(EF,keep=True,fac=None):
    RE={k:[] for k in ('ATLAS','Catalina','both','all','seen')}
    for H in HI:
        z=np.load(W+'/data/i_%g.npz'%H); J,D,X,m,w1,s1=z['J'].astype(int),z['D'].astype(int),z['X'].astype('f8'),int(z['n']),float(z['w']),float(z['st']); U=np.zeros(len(J))
        for sv,u in SV.items(): globals()['rng2']=np.random.default_rng(int(100*H)); own_=-EF[sv]*s1*np.log1p(-np.minimum(night(X,J,m,u),.999999)); U+=own_; t=np.zeros(m); np.add.at(t,J,own_); RE[sv].append(w1*(1-np.exp(-t)).sum())
        t=np.zeros(m); np.add.at(t,J,U); RE['both'].append(w1*(1-np.exp(-t)).sum()); RE['seen'].append(w1*len(np.unique(J))); RE['all'].append(w1*(1-np.exp(-t*(1. if fac is None else fac[0] if H<22 else fac[1]))).sum())
        if keep: IS[H]=dict(J=J,D=D,C=z['C'].astype(int),m=m,w=w1,st=s1,hit=int((t>.7).sum()))
    return RE
EF=effs(); RE=reach(EF); print('Q1 interstellar finds a year for one object per cubic au (2023 skies):'); [print('Q1  ',k,{H:float('%.3g'%v) for H,v in zip(HI,RE[k])}) for k in RE]; print('Q1   simulated finds',{H:IS[H]['hit'] for H in HI},'%.0f s'%(time.time()-t0),flush=True)
sm=lambda y:sum(tot(s,y)-big(s,y) for s in ('ATLAS','Catalina')); yrs=(sum(sm(y) for y in range(2018,2027))+.2*sm(2017))/sm(2023); AC=lambda f,y:sum(f(s,y) for s in ('ATLAS','Catalina')); fb=al/AC(big,2023); fs=(at-al)/sm(2023); print('years of 2023 since 19 Oct 2017: %.2f; all surveys / these two: H<22 %.2f, H>22 %.2f'%(yrs,fb,fs))
E2=np.array(RE['both'])*yrs*np.where(np.array(HI)<22,fb,fs); print('Q1 efficiency set by finds with H < 22:'); EFf=effs(True,True); REf=reach(EFf,False,(fb,fs)); [print('Q1 (H<22) ',k,{H:float('%.3g'%v) for H,v in zip(HI,REf[k])}) for k in REf]; E2lin=np.array(REf['both'])*yrs*np.where(np.array(HI)<22,fb,fs); E2f=np.array(REf['all'])*yrs
print('Q1 objects a year that come within sight at all (V < 22.5):',{H:float('%.3g'%v) for H,v in zip(HI,REf['seen'])}); print('Q1 share of them found by all surveys: linear scaling as frozen',{H:round(float(a/v/yrs),2) for H,a,v in zip(HI,E2,REf['seen'])},'| Amendment 2, linear',{H:round(float(a/v/yrs),2) for H,a,v in zip(HI,E2lin,REf['seen'])},'| Amendment 3',{H:round(float(a/v),2) for H,a,v in zip(HI,REf['all'],REf['seen'])})
def allfinds(m,E,out=None):
    "near-Earth finds of a year if the pointings of the two surveys, with chances multiplied by m, stand for all surveys"
    r={}
    for lo,v in DB.items(): U=m*sum(-E[sv]*np.log1p(-np.minimum(v[sv],.999999)) for sv in SV); r[lo]=float((np.exp(-cum(v['J'],v['D'],U))*(1-np.exp(-U))*v['w'][v['J']]).sum()*v['pop']/v['m'])
    return r
def mult(E): r0=sum(real23[lo] for lo in (19,20,21)); return brentq(lambda lm:sum(allfinds(np.exp(lm),E)[lo] for lo in (19,20,21))-r0,0,8,xtol=.01)
MM=np.exp(mult(EFf)); REg=reach(EFf,False,(MM,MM)); E2g=np.array(REg['all'])*yrs; CG=allfinds(MM,EFf); print('Q1 Amendment 4: multiplier %.2f; finds of all surveys in 2023, calculated/real'%MM,{lo:'%.0f/%d'%(x,real23[lo]) for lo,x in CG.items()},'| share of the objects within sight that are found',{H:round(float(a/v),2) for H,a,v in zip(HI,REg['all'],REg['seen'])}); print('Q1 Amendment 4 reach a year',{H:float('%.3g'%v) for H,v in zip(HI,REg['all'])},flush=True)
CK={}
for lo,v in DB.items():
    U=(fb if lo<22 else fs)*sum(-EFf[sv]*np.log1p(-np.minimum(v[sv],.999999)) for sv in SV); CK[lo]=float((np.exp(-cum(v['J'],v['D'],U))*(1-np.exp(-U))*v['w'][v['J']]).sum()*v['pop']/v['m'])
print('Q1 check, all surveys 2023 with these chances: calculated/real by size',{lo:'%.0f/%d'%(x,real23[lo]) for lo,x in CK.items()},'H<22 %.0f/%d'%(sum(x for lo,x in CK.items() if lo<22),sum(x for lo,x in real23.items() if lo<22)))
for lb,Y in (('ATLAS',np.array(RE['ATLAS'])*yrs),('Catalina',np.array(RE['Catalina'])*yrs),('both',np.array(RE['both'])*yrs),('E2 all surveys',E2)): np.save(W+'/data/reach_%s.npy'%lb.split()[0],np.stack([HI,Y]))
# ---------- closure: the cell method on the finds of the simulated surveys
def isor(h):
    r=[]
    for H in HI: v=IS[H]; x=v['st']*xh(h,v['C']); t=np.zeros(v['m']); np.add.at(t,v['J'],x); r.append(v['w']*(1-np.exp(-t)).sum())
    return np.array(r)
cl={}; true={}
for lo,v in DB.items():
    U=sum(-EF[sv]*np.log1p(-np.minimum(v[sv],.999999)) for sv in SV); p=np.exp(-cum(v['J'],v['D'],U))*(1-np.exp(-U))*v['w'][v['J']]*v['pop']/v['m']; i,j,l=F.split(v['C']); cl[lo]=[np.bincount(i,p,nc[0]),np.bincount(j,p,N.ne),np.bincount(l,p,N.nd),np.bincount(v['mb'].astype(int),p,2)]; true[lo]=p.sum()
print('Q2 closure: simulated ATLAS + Catalina. finds a year by size',{k:round(float(v),1) for k,v in true.items()}); direct=np.array(RE['both']); CR={}
for k,u in FS.items(): h=m4(cellfit(u,cl)); CR[k]=isor(h)/direct; print('Q2 fit on H',k,'| predicted/true',{lo:round(pred(lo,h)/true[lo],2) for lo in DB},'| reach fitted/true',{H:round(float(x),2) for H,x in zip(HI,CR[k])},flush=True)
RR={k:isor(m4(h)) for k,h in RF.items()}
# the same for fast asteroids, with the efficiencies of the large ones
clf={}; truef={}
for lo,v in DB.items():
    U=sum(-EFf[sv]*np.log1p(-np.minimum(v[sv],.999999)) for sv in SV); p=np.exp(-cum(v['J'],v['D'],U))*(1-np.exp(-U))*(v['w']*v['fast'])[v['J']]*v['pop']/v['m']; i,j,l=F.split(v['C']); clf[lo]=[np.bincount(i,p,nc[0]),np.bincount(j,p,N.ne),np.bincount(l,p,N.nd),np.bincount(v['mb'].astype(int),p,2)]; truef[lo]=p.sum()
only_fast(True); print('Q2 closure, only U > 0.6: finds a year by size',{k:round(float(v),1) for k,v in truef.items()}); directf=np.array(REf['both']); CRf={}
for k,u in FS.items(): h=m4(cellfit(u,clf)); CRf[k]=isor(h)/directf; print('Q2 U > 0.6, fit on H',k,'| predicted/true',{lo:round(pred(lo,h)/truef[lo],2) for lo in DB},'| reach fitted/true',{H:round(float(x),2) for H,x in zip(HI,CRf[k])},flush=True)
only_fast(False); RRf={k:isor(m4(h)) for k,h in RFf.items()}
for k,r in RRf.items(): print('E1f reach a year (all surveys, U > 0.6), fit on H',k,{H:float('%.3g'%x) for H,x in zip(HI,r)})
for k,r in RR.items(): print('E1 reach a year (all surveys, repaired second program), fit on H',k,{H:float('%.3g'%x) for H,x in zip(HI,r)})
VAR={}
for dl in (-.3,.3):
    L0=L.copy(); L[:,:,4:]+=dl; setn('v'); e=effs(False); r=reach(e,False); VAR['cat%+.1f'%dl]=np.array(r['both']); L[:]=L0; print('E2 variant, Catalina limits %+.1f: efficiencies'%dl,{k:round(v,2) for k,v in e.items()},'reach/main',{H:round(float(x),2) for H,x in zip(HI,VAR['cat%+.1f'%dl]/direct)},flush=True)
for dl in (-.3,.3):
    L0=L.copy(); L[:,:,4:]+=dl; setn('v'); e=effs(False,True); mm=np.exp(mult(e)); r=reach(e,False,(mm,mm)); VAR['main_cat%+.1f'%dl]=np.array(r['all'])*yrs; L[:]=L0; print('E2f variant, Catalina limits %+.1f: efficiencies'%dl,{k:round(v,2) for k,v in e.items()},'reach/main',{H:round(float(x),2) for H,x in zip(HI,VAR['main_cat%+.1f'%dl]/E2g)},'multiplier %.1f'%mm,flush=True)
np.savez(W+'/data/fitout.npz',E2lin=E2lin,E2g=E2g,MM=MM,CG=np.array([[k,v,real23[k]] for k,v in CG.items()]),CK=np.array([[k,v,real23[k]] for k,v in CK.items()]),HI=HI,E2=E2,yrs=yrs,fb=fb,fs=fs,hit=[IS[H]['hit'] for H in HI],**{'r_'+k:np.array(v) for k,v in RE.items()},**{'c_'+k:v for k,v in CR.items()},**{'k_'+k:v for k,v in RR.items()},**{'v_'+k:v for k,v in VAR.items()},E2f=E2f,**{'rf_'+k:np.array(v) for k,v in REf.items()},**{'cf_'+k:v for k,v in CRf.items()},**{'kf_'+k:v for k,v in RRf.items()}); print('RESULT fit done %.0f s'%(time.time()-t0))
