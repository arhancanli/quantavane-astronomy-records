"""Real pairs (version 2: without stars that have a binary solution in DR4): the frozen estimator with the repaired template, calibration from the artificial skies, controls, splits.  Writes out/result.json."""
import sys,json
from direction import *
NS=int(sys.argv[1]) if len(sys.argv)>1 else 2000;QK=NS/2000 if NS<200 else 1;NQ=lambda n:max(8,int(n*QK));R={};out=open(os.path.join(O,'fit.txt'),'w')
def say(*a): print(*a,flush=True);print(*a,file=out,flush=True)
def cal(pop,fh,tn='main'): r=np.load(os.path.join(O,f'mock_{pop}_{fh:g}'+('' if tn=='main' else '_T'+tn)+'.npz'))['r'];return r.mean(0),r.std(0)/len(r)**.5,r.std(0)
def final(A,s,c):
    """calibrated values: each channel and both, without and with the pole term; distance from Newton (0) and QUMOND (1) in standard errors"""
    o={}
    for l,(i,j) in dict(nopole=(0,1),pole=(2,3)).items():
        a,e=A[[i,j]]/c[[i,j]],s[[i,j]]/abs(c[[i,j]])
        for n,(x,y) in dict(speed=(a[0],e[0]),direction=(a[1],e[1]),both=comb(a,e)).items(): o[l+'_'+n]=[float(x),float(y),float(x/y),float((1-x)/y)]
    return o
def show(t,o): say(f'{t:34s} '+' | '.join(f'{k} {v[0]:+.2f}+-{v[1]:.2f} ({v[3]:.1f} from Q)' for k,v in o.items() if isinstance(v,list)))
W=read('wide');N=len(W['u']);T=template('main');A,S=both(W,T,NS,3);s=S.std(0);R['N']=N;R['raw']=[A.tolist(),s.tolist(),float(np.corrcoef(S[:,2],S[:,3])[0,1]),float(np.corrcoef(S[:,0],S[:,1])[0,1])]
say('wide pairs',N,'raw amplitudes');[say(f'  {n:28s} {a:+.3f} +- {e:.3f}') for n,a,e in zip(NM,A,s)];say('  correlation speed/direction',R['raw'][2:])
c0,ce,cs=cal('main',.25);nw=cal('newton',.25);R['cal']=c0.tolist();R['cal_err']=ce.tolist();R['newton_mock']=[nw[0].tolist(),nw[1].tolist()];R['mock_scatter']=cs.tolist();say('calibration factors (QUMOND skies, 25% hidden companions)',c0.round(3),'+-',ce.round(3),'Newton skies',nw[0].round(3),'+-',nw[1].round(3))
R['main']=final(A,s,c0);show('MAIN thermal, 25% hidden',R['main'])
# version 1: the same rows with the binaries left in, its own calibration (out/result_v1.json), and before the repair: first template and its factors
V=json.load(open(os.path.join(O,'result_v1.json')));Wv=read('wide',binaries=True);Av,Sv=both(Wv,T,NS,3);R['v1']=dict(N=len(Wv['u']),**final(Av,Sv.std(0),np.array(V['cal'])));show('VERSION 1',R['v1']);say('  largest difference to the published values',max(abs(R['v1'][k][0]-V['main'][k][0]) for k in V['main']))
z=np.load(os.path.join(O,'template_old.npz'));Told=Template(z['d'],z['e']);B,Sb=both(Wv,Told,NS,3);R['old']=final(B,Sb.std(0),np.array([.657,.730,.657,.730,1,1]));show('BEFORE the repair',R['old']);B,Sb=both(W,Told,NS,3);co=cal('main',.25,'old');R['cal_old_template']=co[0].tolist();R['oldT_newcal']=final(B,Sb.std(0),co[0]);show('old template, repaired skies',R['oldT_newcal'])
# four numbers together
cv=np.array([c0[2],c0[3],c0[2],c0[3]]);X=A[2:]/cv;C=np.cov((S[:,2:]/cv).T);Ci=np.linalg.inv(C)
from scipy.stats import chi2
R['chi2']={h:[float((X-v)@Ci@(X-v)),float(chi2.sf((X-v)@Ci@(X-v),4))] for h,v in dict(newton=np.array([0,0,0,0.]),qumond=np.array([1,1,0,0.])).items()};R['pole_term']=[float(X[2]),float(C[2,2]**.5),float(X[3]),float(C[3,3]**.5)];say('four numbers against theory (chi2, p; 4 degrees of freedom)',R['chi2'],'pole term',np.round(R['pole_term'],2),'correlation with A',np.corrcoef(S[:,2],S[:,4])[0,1].round(2))
# share of hidden companions: (a) 25% counted before the binaries were taken out, (b) what the speeds themselves prefer
fb=1-N/R['v1']['N'];fl_=(.25-fb)/(1-fb);x=[0,.1,.25,.4];ca=np.array([cal('main',f)[0] for f in x]);cl=np.array([np.interp(fl_,x,ca[:,i]) for i in range(6)]);o=final(A,s,cl);H_=np.array([np.load(os.path.join(O,f'mock_main_{f:g}.npz'))['hist'] for f in x]);g_=np.linspace(0,2,11);bf={}
tl=H_[:,7:].sum(1)                                                                          # part of the pairs above 1.4 v_N: two bound stars without a companion cannot be faster than 2**.5
for nm,q in (('v1',Wv),('v2',W)): t_=float((q['vt']>1.4).mean());bf[nm]=[float(np.interp(t_,tl,x)),t_,float((t_*(1-t_)/len(q['vt']))**.5)]
R['share']=dict(removed=float(fb),left=float(fl_),cal=cl.tolist(),speeds=bf,tail_mock=tl.tolist(),**o);show(f'share left {100*fl_:.0f}% hidden',{k:v for k,v in o.items()});say('pairs above 1.4 v_N: share of hidden companions that gives as many, part of the pairs, error',bf,'skies 0, 10, 25, 40%',np.round(R['share']['tail_mock'],4))
# range of fair choices
R['choices']={}
for pop,lab in dict(main='thermal births',su='births f(e)~e^1.5',qu='births without speed-up',turn='field turning in 220 Myr',fl='flat eccentricities',mix='fully mixed',simple='simple function',two_q1='two-body force, equal masses',two_q05='two-body force, 2:1').items():
    for fh in (0,.1,.25,.4):
        try: c=cal(pop,fh)
        except FileNotFoundError: continue
        o=final(A,s,c[0])
        if pop=='mix':                                                                            # no signal in the velocity direction: speed only
            for l in ('nopole','pole'): o[l+'_both']=o[l+'_speed']
        R['choices'][f'{pop}_{fh:g}']=dict(cal=c[0].tolist(),cal_err=c[1].tolist(),**o);show(f'{lab}, {100*fh:.0f}% hidden',o)
# null directions and controls (raw amplitudes in units of the wide template, then divided by the main factors)
R['null']={}
for w in ('ecl','xy','xz','yz'): a,t=both(W,T,NQ(300),1,w);e=t.std(0);R['null'][w]=[a[:4].tolist(),e[:4].tolist()];say('null direction',w,'speed %+.2f direction %+.2f (sigma, pole free); %+.2f %+.2f (alone)'%(a[2]/e[2],a[3]/e[3],a[0]/e[0],a[1]/e[1]))
k0=(float(np.sqrt((T.d(W['u'])**2).mean())),float(-np.sqrt((T.e(W['u'])**2).mean())));R['control_scale']=k0
for nm in ('control','close'): Q=read(nm);a,t=both(Q,T,NQ(400),1,'true',k0);o=final(a,t.std(0),c0);R[nm]=dict(N=len(Q['u']),pole=[float(a[4]/c0[2]),float(t.std(0)[4]/c0[2])],**o);show(f'CONTROL {nm} N={len(Q["u"])}',o);say('    pole term',np.round(R[nm]['pole'],2))
q1,q2=read('control'),read('close');Q={k:np.concatenate([q1[k],q2[k]]) for k in W};a,t=both(Q,T,NQ(400),1,'true',k0);R['controls_joined']=dict(N=len(Q['u']),**final(a,t.std(0),c0));show('CONTROL both',R['controls_joined'])
# twelve fixed axes spread over the half sky, one at a time: is the scatter what the errors say?
i=np.arange(12)+.5;p=np.pi*(1+5**.5)*i;zz=1-i/12;AX=np.array([np.sqrt(1-zz**2)*np.cos(p),np.sqrt(1-zz**2)*np.sin(p),zz]).T;Z=prep(W,T);rg=np.random.default_rng(12);al=[rg.random(N)*2*np.pi for _ in range(NQ(60))];b_=[]
for a in AX: t=TQ(Z,tens(a,a,N));v=est(Z,[t]);b_.append(v/np.std([est(Z,[t],q) for q in al],0))
b_=np.array(b_);rm=np.sqrt((b_**2).mean(0));k=np.maximum(np.r_[rm[0],rm[1],rm[0],rm[1],1,1],1);R['axes']=dict(speed=b_[:,0].tolist(),direction=b_[:,1].tolist(),rms_speed=float(rm[0]),rms_direction=float(rm[1]),**final(A,s*k,c0));say('twelve axes, value/error: speed',b_[:,0].round(1),'rms',rm[0].round(2),'direction',b_[:,1].round(1),'rms',rm[1].round(2));show('errors raised by this scatter',{q:v for q,v in R['axes'].items() if q[:2] in('no','po')})
# splits (after the fact)
R['splits']={};b=np.degrees(np.arcsin(W['k'][:,2]))
for nm,k in {'u 0.5-1.4':W['u']<1.4,'u 1.4-3':(W['u']>=1.4)&(W['u']<3),'u above 3':W['u']>=3,'nearer than 350 pc':W['D']<350,'farther':W['D']>=350,'latitude above 30':abs(b)>30,'latitude below 30':abs(b)<=30,'north':b>0,'south':b<=0,'error below 0.2':W['et']<.2}.items():
    q=sub(W,k);a,t=both(q,T,NQ(150),4);o=final(a,t.std(0),c0);R['splits'][nm]=dict(N=int(k.sum()),**o);show(f'{nm} N={k.sum()}',{q:o[q] for q in ('nopole_both','pole_both')})
# the random draw that makes the error ellipses round: 20 other draws of the same kind
r=[];t=[]
for i in range(20): q=read('wide',2000+i);a,e=both(q,T,NQ(40),i);r.append(a);t.append(e.std(0))
r=np.array(r);t=np.mean(t,0);R['draws']=dict(n=20,mean=r.mean(0).tolist(),scatter=r.std(0,ddof=1).tolist(),err=t.tolist(),N=len(q['u']),**final(r.mean(0),t,c0));say('20 other draws: raw mean',r.mean(0).round(3),'scatter',r.std(0,ddof=1).round(3));show('mean of 20 draws',R['draws'])
# the neighbour cut of version 1 left out (more pairs); the pairs with a binary star alone
r=[];t=[];r3=[];t3=[]
for i in range(10):
    q=read('wide',2000+i);q3=read('neighbour',2000+i);Q={k:np.concatenate([q[k],q3[k]]) for k in q};a,e=both(Q,T,NQ(40),i);r.append(a);t.append(e.std(0))
r=np.array(r);R['no_neighbour_cut']=dict(N=len(Q['u']),**final(r.mean(0),np.mean(t,0),c0));show(f'neighbour cut left out N={len(Q["u"])}',R['no_neighbour_cut'])
def column(c):
    with gzip.open(os.path.join(H,'..','data','pairs.csv.gz'),'rt') as h: next(h);return [np.array([[float(x) for x in r.split(',')[3:10]] for r in h_ if r[0]==c]) for h_ in [h]][0]
q0,q3=column('0'),column('3');qq=np.concatenate([q0,q3]);cut=np.r_[np.zeros(len(q0),bool),np.ones(len(q3),bool)];k,el,eb=axes(qq[:,0],qq[:,1]);g=field_dir(k,qq[:,2]);p=np.deg2rad(qq[:,6]);n=np.sin(p)[:,None]*el+np.cos(p)[:,None]*eb;e1=frame(dict(g=g,k=k))[0];c=2*(n*e1).sum(1)**2-1
sh=lambda x,e:[[float(cut[i].mean()),float(cut[i].std()/i.sum()**.5),int(i.sum())] for a_,b_ in zip(e[:-1],e[1:]) for i in [(x>=a_)&(x<b_)]]
R['neighbour']=dict(removed=int(cut.sum()),of=len(cut),angle=sh(c,[-1,-.8,-.3,.3,.8,1.01]),u=sh(qq[:,5],EU),latitude=sh(abs(qq[:,1]),[0,10,20,30,45,60,91]));say('neighbour cut: part removed by cos 2phi',np.round(R['neighbour']['angle'],4).tolist(),'by u',np.round(R['neighbour']['u'],3).tolist(),'by latitude',np.round(R['neighbour']['latitude'],3).tolist())
rm_=sub(Wv,~np.isin(Wv['row'],W['row']));a,t=both(rm_,T,NQ(400),5);R['removed']=dict(N=len(rm_['u']),**final(a,t.std(0),c0));show(f'removed pairs alone N={len(rm_["u"])}',R['removed'])
# positions alone: excess of pairs along an axis, h = sum sb cos2phi / sum sb^2
def shape(Q,a,lo=0): sb=1-(Q['k']*a).sum(1)**2;p=a-(Q['k']*a).sum(1)[:,None]*Q['k'];p=p/np.sqrt(sb)[:,None];c=2*(Q['n']*p).sum(1)**2-1;k=Q['s']>lo;return float((sb*c)[k].sum()/(sb*sb)[k].sum()),float(np.sqrt((sb*sb)[k].sum()/2)/(sb*sb)[k].sum()),int(k.sum())
R['shape']=dict(pole_wide10=shape(W,np.broadcast_to(ez,W['k'].shape),1e4),pole_wide=shape(W,np.broadcast_to(ez,W['k'].shape)),field_wide=shape(W,W['g']));Q=read('control');R['shape']['pole_control']=shape(Q,np.broadcast_to(ez,Q['k'].shape));R['shape']['field_control']=shape(Q,Q['g']);say('positions: excess along an axis, error, pairs',R['shape'])
# sky jackknife, 40 regions
l=np.arctan2(W['k'][:,1],W['k'][:,0]);bb=np.digitize(b,np.quantile(b,[.25,.5,.75]));reg=np.zeros(N,int)
for i in range(4): k=bb==i;reg[k]=i*10+np.digitize(l[k],np.quantile(l[k],np.arange(1,10)/10))
Z=prep(W,T);T1,T2=TQ(Z,axis(W,'true')),TQ(Z,axis(W,'pole'))
def on(k): z={q:(v[k] if isinstance(v,np.ndarray) else v) for q,v in Z.items()};t=[(x[k],y[k]) for x,y in (T1,T2)];return np.concatenate([est(z,t[:1]),est(z,t)[[0,2,1,3]]])
J=np.array([on(reg!=r) for r in range(40)]);je=np.sqrt(39/40*((J-J.mean(0))**2).sum(0));R['jack']=final(A,je,c0);show('errors from 40 sky regions',R['jack'])
# the statistic of Albon (2026) on these pairs
def Dstat(Q,rng=None):
    k=(Q['s']>9400)&(Q['s']<5e4);Z=frame(Q);a=np.degrees(np.arctan2(abs((Q['n']*Z[1]).sum(1)),abs((Q['n']*Z[0]).sum(1))))[k];v=Q['vt'][k];i=rng.integers(0,len(v),len(v)) if rng else slice(None);a,v=a[i],v[i];return (np.median(v[a<30]**2)-np.median(v[a>60]**2))/np.median(v)**2
rg=np.random.default_rng(8);dd=[Dstat(W,rg) for _ in range(NQ(1000))];R['D']=[float(Dstat(W)),float(np.std(dd)),int(((W['s']>9400)&(W['s']<5e4)).sum()),float(np.load(os.path.join(O,'mock_main_0.25.npz'))['D'].mean()),float(np.load(os.path.join(O,'mock_newton_0.25.npz'))['D'].mean())];say('D statistic, error, pairs, expected QUMOND, Newton',np.round(R['D'],3))
R['sample']=dict(s=np.percentile(W['s'],[16,50,84]).tolist(),D=float(np.median(W['D'])),u=np.histogram(W['u'],EU)[0].tolist(),R=float(W['R'].mean()),n9400=int((W['s']>9400).sum()),n5000=int((W['s']>5000).sum()),med_ctrl=float(np.median(read('close')['vt'])),kpair=float(np.percentile(W['s'],50)))
q=W['et']<.12;c=(2*(W['n']*W['w']).sum(1)**2-1)[q];sb=1-((W['k']*W['g']).sum(1))**2;hh=lambda n:(lambda h:float((sb**2*h).sum()/(sb**2).sum()))(np.interp(np.log(W['u']),np.log([.19,.39,.63,1.02,1.61,2.53,4.38,9.17]),np.array(tables(n,'r')).mean(0)[:,3]))
R['populations']=dict(cos2psi=float(c.mean()),cos2psi_err=float(c.std()/len(c)**.5),n=int(q.sum()),flat=float(np.array(tables('fl','r')).mean(0)[3:,2].mean()),h_main=hh('main'),h_mix=hh('mix'))
json.dump(R,open(os.path.join(O,'result.json'),'w'),indent=1);say('RESULT fit done')
