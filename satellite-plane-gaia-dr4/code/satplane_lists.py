"""program 2: poles near the plane, chance with simulated errors, share and limit, for every published list of the family of the Large Magellanic Cloud.
p = share of 4000 random sets (directions flat along the great circle, speeds and DR4 errors simulated) whose number of poles, a sum of fractions as in the data, is as large as observed."""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_lists.py
sys.argv=['x','P','0','lmcfam=1','new=1']
exec(open('code/satplane_second.py').read())
NEWK=[d['key'] for d in NEW]; X={s.key:s for s in H4}; F0=[s.key for s in H4 if s.f and s.key not in NEWK]; CLK=[s.key for s in H4 if not s.f]; rng=np.random.default_rng(41); NN=4000
kk={d['name'].replace('ö','o'):d['key'] for d in json.load(open('data/sample_dr3.json'))}; kk.update({'Bootes I':'bootes_1'})
low=lambda L: [next(k for n,k in kk.items() if n==x or n==x+' I') for x in L]
ex=json.load(open('data/lists_extra.json'))['lists']; B4=['carina_2','carina_3','horologium_1','hydrus_1']; R6=B4+['phoenix_2','reticulum_2']
LI=[('nobody left out',[]),('Kallivayalil 2018, Patel 2020 long-term',B4),('Erkal and Belokurov 2020, Patel 2020 all; the rule',R6),('Vasiliev 2024 present members, Cerny 2026, own orbits: MAIN SAMPLE',R6+['delve_2']),('Battaglia 2022, with Tucana IV and Grus II',low(ex['Battaglia 2022 likely + possible + captured (8)'])),('Vasiliev 2024 present and past, P above 0.2',low(ex['Vasiliev 2024 present + past P>0.2 (13)']))]
nul={}
for k,s in X.items():      # random sets: the same fraction-of-a-pole statistic as in the data
    z=np.zeros(NN); ph=rng.random(NN)*2*np.pi; sp=np.hypot(*rng.normal(0,SIG,(2,NN))); er=rng.multivariate_normal([0,0],m4[k][1],NN); Ai=np.linalg.inv(s.A); near=s.cos>=.8
    if near.any():
        for i in range(NN): z[i]=ring(s,Ai@(sp[i]*np.array([np.cos(ph[i]),np.sin(ph[i])])-s.b*s.v0-s.c)+er[i],m4[k][1])[near].sum()
    nul[k]=z
def pb(o,p):               # whole numbers: exact chance of N or more, straight line between them
    q=np.array([1.])
    for x in p: q=np.convolve(q,[1-x,x])
    t=np.append(q[::-1].cumsum()[::-1],0); k=int(np.floor(o)); return t[k],t[k+1]
G_=lambda K: sum(X[k].g4 for k in K); TC=G_(CLK)
def line(nm,K):
    o=sum(wc(X[k].w4,X[k],1) for k in K); m=sum(wc(X[k].w4,X[k],-1) for k in K); pr=[float((X[k].cos>=.8).mean()) for k in K]; p=(sum(nul[k] for k in K)>=o).mean(); a,b=pb(o,pr); T=G_(K); w=np.exp(T-T.max()); c=np.cumsum(w.sum((1,2)))/w.sum()
    A,Bb=np.exp(T-T.max()),np.exp(TC-TC.max()); fp=(A*Bb.sum(0)[None]).sum((1,2)); fp/=fp.sum(); c2=np.cumsum(fp); J=np.einsum('fkc,gkc->fg',A,Bb); J/=J.sum(); less=np.triu(J,1).sum()+.5*np.trace(J)
    r=dict(name=nm,n=len(K),plus=o,chance=sum(pr),p_sim=float(p),p_floor=float(a),p_ceil=float(b),minus=m,lnB=float(L(T)),f=float(np.interp(.5,c,ff)),lo=float(np.interp(.025,c,ff)),hi=float(np.interp(.975,c,ff)),f_cl=float(np.interp(.5,c2,ff)),lim=float(np.interp(.95,c2,ff)),less=float(less))
    print('%-68s n=%2d +cone %.2f chance %.2f p(sim) %.4f, P(N>=%d) %.3f P(N>=%d) %.3f | -cone %.1f | lnB %.2f f %.2f (%.2f-%.2f) | classical shape: f %.2f < %.2f, P(faint<classical) %.3f'%(nm,len(K),o,sum(pr),p,int(o),a,int(o)+1,b,m,r['lnB'],r['f'],r['lo'],r['hi'],r['f_cl'],r['lim'],less)); return r
res=[line(nm,[k for k in F0 if k not in out]) for nm,out in LI]; M35=[k for k in F0 if k not in LI[3][1]]
res.append(line('main sample and three galaxies announced later',M35+NEWK)); res.append(line('main sample, Hercules II and Pegasus VIII only',M35+NEWK[:2])); res.append(line('main sample without Leo IV and Pegasus IV',[k for k in M35 if k not in('leo_4','pegasus_4')])); res.append(line('first version, 34 (Bootes V and Draco III lost)',[k for k in F0 if k not in R6+['bootes_5','draco_3']]))
res.append(line('main sample beyond 60 kpc',[k for k in M35 if X[k].d['dgc']>=60])); res.append(line('main sample nearer than 60 kpc',[k for k in M35 if X[k].d['dgc']<60]))
o=sum(wc(X[k].w4,X[k],1) for k in CLK); pr=[float((X[k].cos>=.8).mean()) for k in CLK]; p=(sum(nul[k] for k in CLK)>=o).mean(); print('classical +cone %.2f chance %.2f p(sim) %.4f P(N>=%d) %.4f P(N>=%d) %.4f'%(o,sum(pr),p,int(o),pb(o,pr)[0],int(o)+1,pb(o,pr)[1]))
print('new galaxies:',[(k,round(wc(X[k].w4,X[k],1),2),round(float((X[k].cos>=.8).mean()),2),round(float(np.degrees(np.arccos((X[k].w4*X[k].cos).sum())))) ) for k in NEWK])
json.dump(dict(lists=res,classical=dict(plus=o,chance=sum(pr),p_sim=float(p),p_floor=float(pb(o,pr)[0]),p_ceil=float(pb(o,pr)[1])),in_main=[(k,round(wc(X[k].w4,X[k],1),3)) for k in M35 if wc(X[k].w4,X[k],1)>.2]),open('data/lists_program2.json','w'),indent=0); print('in the cone, main sample:',[(k,round(wc(X[k].w4,X[k],1),2)) for k in M35 if wc(X[k].w4,X[k],1)>.2]); print('RESULT lists',len(res))
