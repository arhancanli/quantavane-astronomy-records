"""program 1. python satplane_eval.py P [number of simulations] [drop=name,name tag=name] : questions (a) and (b) of RULE.md for the published or the own motions"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_eval.py
from satplane_model import *
MODE=sys.argv[1]; rng=np.random.default_rng(204); st=140.
opt=dict(a.split('=') for a in sys.argv[3:]); L=[d for d in sample() if d['key'] not in opt.get('drop','').split(',')]; TAG=opt.get('tag',MODE)
if MODE=='P':
    D3={d['key']:([d['pmra'],d['pmdec']],cov3(d)) for d in L}; t=json.load(open('data/pm_dr4_delpino.json')); D4={k:([v['pmra'],v['pmdec']],cov(v['e1'],v['e2'],v['rho'])) for k,v in t.items()}
    D4['lmc']=([1.843,0.347],cov(.006,.015,0)); D4['sagittarius_1']=([-2.679,-1.394],cov(.003,.003,0))   # LMC: Gaia Collaboration 2026 (2612.04025); Sagittarius: An 2024, no DR4 value
else:
    O={}
    for l in open('data/pm_own_good.jsonl'): r=json.loads(l); O[r['key'],r['rel']]=r
    D3={k:([v['pmra'],v['pmdec']],cov(v['e1'],v['e2'],v['rho'])+np.eye(2)*SYS3**2) for (k,r),v in O.items() if r=='gaiadr3'}; D4={k:([v['pmra'],v['pmdec']],cov(v['e1'],v['e2'],v['rho'])+np.eye(2)*0.004**2) for (k,r),v in O.items() if r=='gaiadr4'}
    for d in L:
        if d['key'] in('lmc','sagittarius_1'): D3[d['key']]=([d['pmra'],d['pmdec']],cov3(d))
    D4['lmc']=([1.843,0.347],cov(.006,.015,0)); D4['sagittarius_1']=([-2.679,-1.394],cov(.003,.003,0))
L3=[d for d in L if d['key'] in D3]; G3,I3=evalset(L3,[D3[d['key']][0] for d in L3],[D3[d['key']][1] for d in L3],st,rng,8000)
W3=G3.sum(0)+PRI; W3-=lse(W3); cl3=np.array([d['grp']=='classical' for d in L3]); Wcl=G3[cl3].sum(0)+PRI; Wcl-=lse(Wcl)
L4=[d for d in L if d['key'] in D4]; G4,I4=evalset(L4,[D4[d['key']][0] for d in L4],[D4[d['key']][1] for d in L4],st,rng,8000); fa4=np.array([d['grp']=='faint' for d in L4])
print(MODE,'DR3:',len(L3),'DR4:',len(L4),'faint DR4',fa4.sum())
def post(T,nm):
    P=T.sum(0)+PRI; w=np.exp(P-lse(P)); cf=np.cumsum(w.sum((1,2))); q=[float(np.interp(p,cf,FG)) for p in(.025,.16,.5,.84,.975)]
    print('  %-22s n=%2d ln B(plane/chance)=%.2f  f=%.2f (68%%: %.2f-%.2f; 95%%: %.2f-%.2f) co-share %.2f'%(nm,len(T),lse(P),q[2],q[1],q[3],q[0],q[4],(w.sum((0,1))*CG).sum()))
ix3={d['key']:i for i,d in enumerate(L3)}
print('(a3)'); post(G3[cl3],'classical DR3');post(G4[~fa4],'classical DR4');post(G3[~cl3],'faint DR3 (all)'); com=[i for i,d in enumerate(L4) if d['grp']=='faint' and d['key'] in ix3]; post(G3[[ix3[L4[i]['key']] for i in com]],'faint DR3 (same as 4)'); post(G4[fa4],'faint DR4'); post(G4,'all DR4')
# out-of-sample claim: plane as in the classical ones, asked of the faint ones
print('  faint DR4 under the plane model learnt from the classical DR3 alone: ln B = %.2f'%lse(Wcl+G4[fa4].sum(0)))
# (a1)
def cones(I,Ls,nm):
    p=np.array([coneprob(np.cos(np.radians(i['smin']))) for i in I]); co=sum(i['co'] for i in I); ct=sum(i['ct'] for i in I)
    u=rng.random((200000,len(p))); a=(u<p).sum(1); b=((u>=p)&(u<2*p)).sum(1)
    print('  %-14s n=%2d possible %2d | +cone %.1f (chance %.1f, whole numbers P(N>=%d)=%.4f P(N>=%d)=%.4f) | -cone %.1f | both %.1f (chance %.1f)'%(nm,len(I),(p>0).sum(),co,p.sum(),int(co),(a>=int(co)).mean(),int(co)+1,(a>int(co)).mean(),ct,co+ct,2*p.sum()))
print('(a1)'); I4a=np.array(I4,dtype=object)
cones([i for i in I3 if i['grp']=='classical'],0,'classical DR3'); cones([i for i in I4 if i['grp']=='classical'],0,'classical DR4'); cones([i for i in I3 if i['grp']=='faint'],0,'faint DR3'); cones([i for i in I4 if i['grp']=='faint'],0,'faint DR4')
# (a2) best normal over the sphere
def fib(n): i=np.arange(n)+.5; z=1-2*i/n; ph=np.pi*(1+5**.5)*i; return np.array([np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z]).T
NN=fib(3000)
def best(Ls,D,nm,ns=4000):
    X,P=[],[]
    for d in Ls:
        x,v=gal(d['ra'],d['dec'],np.array([d['D']]),np.array([D[d['key']][0][0]]),np.array([D[d['key']][0][1]]),np.array([d['v']])); X.append(x[0]/np.linalg.norm(x[0])); P.append(poles(x,v)[0])
    X=np.array(X);P=np.array(P); c=P@NN.T; co=(c>.8).sum(0); bo=(abs(c)>.8).sum(0)
    a=np.cross(X,[0.,0,1]); a/=np.linalg.norm(a,axis=1)[:,None]; b=np.cross(X,a); mc=[];mb=[]
    for _ in range(ns):
        ph=rng.random(len(X))*2*np.pi; q=(np.cos(ph)[:,None]*a+np.sin(ph)[:,None]*b)@NN.T; mc.append((q>.8).sum(0).max()); mb.append((abs(q)>.8).sum(0).max())
    mc,mb=np.array(mc),np.array(mb); l,bb=lb(NN[co.argmax()]); sep=np.degrees(np.arccos(NN[co.argmax()]@n0)); l2,b2=lb(NN[bo.argmax()])
    print('  %-10s n=%d best +cone %d at (l,b)=(%.0f,%.0f), %.0f deg from the published normal; chance best %.1f, p=%.4f | best both cones %d at (%.0f,%.0f), p=%.4f'%(nm,len(X),co.max(),l[0],bb[0],sep,mc.mean(),(mc>=co.max()).mean(),bo.max(),l2[0],b2[0],(mb>=bo.max()).mean()))
    return P
print('(a2)'); best([d for d in L4 if d['grp']=='classical'],D4,'classical'); best([d for d in L4 if d['grp']=='faint'],D4,'faint'); best(L4,D4,'all')
# (b)
B=[(i,ix3[d['key']]) for i,d in enumerate(L4) if d['key'] in ix3 and (d['grp']=='faint' or d['key'] not in('lmc','sagittarius_1'))]; Bf=[(i,j) for i,j in B if fa4[i]]; dG=np.array([G4[i]-G3[j] for i,j in Bf])
M=lse(W3+dG.sum(0)); Mc=lse(Wcl+dG.sum(0)); Mcl=lse(W3+np.array([G4[i]-G3[j] for i,j in B if not fa4[i]]).sum(0)) if any(not fa4[i] for i,j in B) else np.nan
# simulate with the real DR4 errors
PO=[]
for i,j in Bf:
    d=L4[i]; p,D,v=draw(rng,d,D3[d['key']][0],D3[d['key']][1],6000); cq,s,vt=geo(d,p,D,v); PO.append((d,p,cq,s,np.exp(-vt**2/2/st**2)))
room=[n for n,(d,p,cq,s,w) in enumerate(PO) if np.sqrt(np.average((cq-np.average(cq,weights=w))**2,weights=w))>0.03 and I3[Bf[n][1]]['co']>.25]
w3=np.exp(W3).ravel()
def sim(mo):
    if mo=='B': a,b,c=np.unravel_index(rng.choice(w3.size,p=w3/w3.sum()),W3.shape); f,k,cc=FG[a],KG[b],CG[c]
    T=np.zeros_like(W3); da=[]
    for n,(d,p,cq,s,w) in enumerate(PO):
        wt=w*lnpl(cq,s,f,k,cc) if mo=='B' else w; t=p[rng.choice(len(wt),p=wt/wt.sum())]; m3,C3=D3[d['key']]; C4=np.array(D4[d['key']][1]); C4=np.minimum(1,0.98*np.sqrt(np.linalg.det(C3)/np.linalg.det(C4)))*C4 if np.linalg.det(C4)>np.linalg.det(C3) else C4
        Ki=C4@np.linalg.inv(C3); m4=t+Ki@(np.array(m3)-t)+rng.multivariate_normal([0,0],C4-Ki@C4,check_valid='ignore'); q,D,v=draw(rng,d,m4,C4,300); c_,s_,vt=geo(d,q,D,v); Ep,Em,_=Epm(c_,vt,st); T+=lnBF(Ep,Em,float(np.median(s_)))-G3[Bf[n][1]]
        if n in room: ww=np.exp(-vt**2/2/st**2); da.append((ww*np.degrees(np.arccos(np.clip(c_,-1,1)))).sum()/ww.sum()-I3[Bf[n][1]]['ang'])
    return lse(W3+T),lse(Wcl+T),np.mean(da)
NS=int(sys.argv[2]) if len(sys.argv)>2 else 500
RA,RB=np.array([sim('A') for _ in range(NS)]),np.array([sim('B') for _ in range(NS)]); tA,tB=np.percentile(RA[:,0],95),np.percentile(RB[:,0],5)
obs=(M,Mc,np.mean([I4[Bf[n][0]]['ang']-I3[Bf[n][1]]['ang'] for n in room]))
print('(b) faint with DR3 and DR4:',len(Bf),' power: TOWARDS|plane %.2f, AWAY|chance %.2f'%(((RB[:,0]>tA)&(RB[:,0]>=tB)).mean(),((RA[:,0]<tB)&(RA[:,0]<=tA)).mean()))
for nm,j in(('M (the number)',0),('M claim',1),('degrees',2)):
    print('  %-15s observed %.2f | chance %.2f (16-84: %.2f %.2f) share of chance >= obs %.3f | plane %.2f (%.2f %.2f) share of plane <= obs %.3f'%(nm,obs[j],*np.percentile(RA[:,j],[50,16,84]),(RA[:,j]>=obs[j]).mean() if j<2 else (RA[:,j]<=obs[j]).mean(),*np.percentile(RB[:,j],[50,16,84]),(RB[:,j]<=obs[j]).mean() if j<2 else (RB[:,j]>=obs[j]).mean()))
v='TOWARDS' if M>tA and M>=tB else 'AWAY' if M<tB and M<=tA else 'UNDECIDED'; print('  95%% point of chance %.2f, 5%% point of plane %.2f -> %s ; classical (not blind) M=%.2f'%(tA,tB,v,Mcl))
print('  room:',[(PO[n][0]['key'],round(I3[Bf[n][1]]['ang']),round(I4[Bf[n][0]]['ang'])) for n in room])
json.dump(dict(I3=I3,I4=I4,M=M,Mc=Mc,RA=RA.tolist(),RB=RB.tolist(),room=[PO[n][0]['key'] for n in room],per={L4[i]['key']:[float(lse(Wcl+G3[j])),float(lse(Wcl+G4[i]))] for i,j in Bf}),open(f'data/eval_{TAG}.json','w'))
