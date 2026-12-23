"""Program B, step 2: the clock over all eight sectors (one count of cycles, ephemeris, change of period), the alias test in barycentric time, and the second period.
Reads data/curve_b_sNNN.csv, writes results/b_clock.json and results/b_clock.txt. usage: python b_clock.py"""
import json,os,sys,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import b_tools as A
R=os.path.join(A.H,'..','results',''); tau=A.tau; F0=30.0633; L=A.curves(); S=sorted(L); O={}; out=open(R+'b_clock.txt','w')
def say(*a): print(*a,flush=True); print(*a,file=out)
def one(q,f):
    """time of maximum of the wave nearest the middle of the curve, its error, half amplitude (smear of the frame taken out), error, half amplitude of the double frequency, error"""
    c,C,_=A.lin(q['t'],q['r'],[f,2*f],q['w']); a=np.hypot(c[1],c[2]); e=np.sqrt((C[1,1]+C[2,2])/2); tm=np.average(q['t'],weights=q['w']**2); p=np.arctan2(c[2],c[1])/tau; k=abs(np.sinc(f*q['dt'])); k2=abs(np.sinc(2*f*q['dt']))
    return (round(tm*f-p)+p)/f,e/a/tau/f,a/k,e/k,np.hypot(c[3],c[4])/k2,np.sqrt(C[3,3])/k2
# 1. ephemeris: for every frequency the best common phase of the eight times of maximum
V={s:one(L[s],F0) for s in S}; g=np.arange(F0-.0012,F0+.0012,2e-7); t=np.array([V[s][0] for s in S]); e=np.array([max(V[s][1],2/86400) for s in S]); ref=int(np.argmin(e)); d=t-t[ref]; ch=np.empty(len(g)); of=np.empty(len(g)); w=1/(e*F0)**2
for i in range(0,len(g),20000):
    x=d[None]*g[i:i+20000,None]; x0=x-np.round(x)
    for _ in range(3): m=(x0*w).sum(1)/w.sum(); x0=x-m[:,None]; x0=x0-np.round(x0)+m[:,None]
    m=(x0*w).sum(1)/w.sum(); ch[i:i+20000]=((x0-m[:,None])**2*w).sum(1); of[i:i+20000]=m
j=int(ch.argmin()); far=np.abs(g-g[j])>1.7e-4; k=np.where(far)[0][ch[far].argmin()]; O['chi2_best'],O['chi2_next'],O['f_next']=float(ch[j]),float(ch[k]),float(g[k])
f=g[j]; T0=t[ref]+of[j]/f; n=np.round((t-T0)*f); B=np.column_stack([np.ones(len(n)),n]); c=np.linalg.lstsq(B/e[:,None],t/e,rcond=None)[0]; C=np.linalg.inv((B/e[:,None]).T@(B/e[:,None])); x2=(((t-B@c)/e)**2).sum(); kk=max(1,(x2/(len(n)-2))**.5); ns=round(-C[0,1]/C[1,1]); T1=c[0]+ns*c[1]
f0=1/c[1]; O.update(f0=f0,e_f0=np.sqrt(C[1,1])*kk*f0**2,P=c[1],e_P=np.sqrt(C[1,1])*kk,T0=2457000+T1,e_T0=np.sqrt(C[0,0]+2*ns*C[0,1]+ns**2*C[1,1])*kk,span=float(max(L[s]['t'][-1] for s in S)-min(L[s]['t'][0] for s in S)),cycles=float((max(L[s]['t'][-1] for s in S)-min(L[s]['t'][0] for s in S))*f0))
B3=np.column_stack([B,n**2]); c3=np.linalg.lstsq(B3/e[:,None],t/e,rcond=None)[0]; C3=np.linalg.inv((B3/e[:,None]).T@(B3/e[:,None])); O['Pdot'],O['e_Pdot']=2*c3[2]/c3[1],2*np.sqrt(C3[2,2])/c3[1]*kk
O['sector']={s:dict(tmax=2457000+V[s][0],e_tmax_s=V[s][1]*86400,amp=V[s][2],e_amp=V[s][3],amp2=V[s][4],e_amp2=V[s][5],omc_s=float(r)*86400,frames=len(L[s]['t'])) for s,r in zip(S,t-B@c)}
say('1. clock: f %.6f +- %.6f a day, P %.9f +- %.9f d = %.5f min, T0 BJD_TDB %.5f +- %.5f; chi2 %.1f for %d; next count of cycles chi2 %.0f (f %.6f); period change %.1e +- %.1e'%(f0,O['e_f0'],O['P'],O['e_P'],O['P']*1440,O['T0'],O['e_T0'],x2,len(S)-2,O['chi2_next'],O['f_next'],O['Pdot'],O['e_Pdot']))
for s in S: say('   S%d'%s,{k:round(v,5) if k=='tmax' else round(v,2) for k,v in O['sector'][s].items()})
# 2. alias test: a false frequency is tied to the clock of the spacecraft, so in barycentric time it moves from sector to sector
O['alias']={}
for nm,ks in (('true',0),('215',-1),('187',1)):
    q=[]
    for s in S: fs=432.; q.append(A.ff(L[s]['t'],L[s]['r'],L[s]['w'],F0 if ks==0 else fs+ks*F0,.06)[:2])
    F,E=np.array(q).T; m=(F/E**2).sum()/(1/E**2).sum(); O['alias'][nm]=dict(f=F.tolist(),e=E.tolist(),mean=m,chi2=float((((F-m)/E)**2).sum())); say('2. alias',nm,'mean %.4f, chi2 of one constant frequency %.1f for %d'%(m,O['alias'][nm]['chi2'],len(S)-1),'deviations',(F-m).round(4).tolist())
# 3. half and one and a half times the frequency (do odd and even turns differ?)
O['half']={}
for s in S: c,C,_=A.lin(L[s]['t'],L[s]['r'],[f0,f0/2,1.5*f0],L[s]['w']); O['half'][s]=[float(np.hypot(c[3],c[4])),float(np.hypot(c[5],c[6])),float(np.sqrt(C[3,3]))]
say('3. half amplitude at f/2, 3f/2, error (e/s):',{s:[round(x,2) for x in v] for s,v in O['half'].items()})
# 4. the rest after the clock and its double are taken out: power summed over the seven sectors with 200 s and 600 s frames
fr=np.arange(2.5,215,.004); P={}
for s in S:
    q=L[s]; q['x']=q['r']-A.lin(q['t'],q['r'],[f0,2*f0] if s>7 else [f0],q['w'])[2]; m=fr<min(215,.5/q['dt']-.2); P[s]=np.full(len(fr),np.nan); P[s][m]=A.ls(q['t'],q['x'],fr[m],q['w'])*(len(q['t'])-3)/2
fast=[s for s in S if s>7]; St=np.nansum([P[s] for s in fast],0); g=fr>5; pk=[]
for j in np.where(g)[0][St[g].argsort()[::-1]]:
    if all(abs(fr[j]-fr[k])>.15 for k in pk): pk.append(j)
    if len(pk)==9: break
O['peaks']=[(float(fr[k]),float(St[k])) for k in pk]; O['z7']=float(np.nanmax(P[7][(fr>13.1)&(fr<13.3)])); np.savez_compressed(R+'b_rest_spectrum.npz',f=fr.astype('f4'),power=St.astype('f4')); say('4. rest, sum of seven sectors (mean %.1f):'%St[g].mean(),[(round(a,3),round(b,1)) for a,b in O['peaks']],'sector 7 alone near 13.2: %.1f'%O['z7'])
O['rest_top']={s:float(fr[g][np.nanargmax(np.where(np.isfinite(P[s][g]),P[s][g],-1))]) for s in S}; say('   highest peak of the rest in each sector',O['rest_top'])
rng=np.random.default_rng(5); mx=[]; mb=[]
for k in range(24):
    a=np.zeros(len(fr)); b=np.zeros(len(fr))
    for s in fast:
        q=L[s]; m=np.isfinite(P[s]); x=rng.permutation(q['x']); a[m]+=A.ls(q['t'],x,fr[m],q['w'])*(len(x)-3)/2; h=int(.05/q['dt']); n=len(x)//h; i=(rng.permutation(n)[:,None]*h+np.arange(h)).ravel(); y=q['x'].copy(); y[:n*h]=q['x'][i]; b[m]+=A.ls(q['t'],y,fr[m],q['w'])*(len(x)-3)/2
    mx.append(a[g].max()); mb.append(b[g].max())
O['shuffle'],O['shuffle72']=float(max(mx)),float(max(mb)); say('   largest peak in 24 shuffled sets: single points %.1f, blocks of 72 min %.1f'%(max(mx),max(mb)))
def wm(v): a,b=np.array([x[:2] for x in v if np.isfinite(x[0])]).T; m=(a/b**2).sum()/(1/b**2).sum(); x=(((a-m)/b)**2).sum()/(len(a)-1); return float(m),float((1/b**2).sum()**-.5*max(1,x**.5)),float(x)
G={n:[A.ff(L[s]['t'],L[s]['x'],L[s]['w'],fc,.05) if s>7 or fc<20 else (np.nan,np.nan,0) for s in S] for n,fc in (('second',13.204),('difference',f0-13.204),('double',26.408),('double difference',2*(f0-13.204)),('sum',f0+13.204))}
O['lines']={n:wm(v) for n,v in G.items()}; O['second_by_sector']={s:list(map(float,v)) for s,v in zip(S,G['second'])}
for n,v in O['lines'].items(): say('   line',n,'%.4f +- %.4f (chi2 per degree of freedom %.1f)'%v)
mo=O['lines']['second'][0]; O['P2']=1440/mo; O['e_P2']=1440/mo**2*O['lines']['second'][1]; say('   second period %.3f +- %.3f min'%(O['P2'],O['e_P2']))
ph={}; am={}
for s in S:
    q=L[s]; c,C,_=A.lin(q['t'],q['x'],[mo],q['w']); ph[s]=float((mo*(3618.94788)-np.arctan2(c[2],c[1])/tau)%1); am[s]=[float(np.hypot(c[1],c[2])/abs(np.sinc(mo*q['dt']))),float(np.sqrt(C[1,1])/abs(np.sinc(mo*q['dt'])))]
O['second_amp']=am; say('   half amplitude of the second wave (e/s)',{s:(round(a[0],2),round(a[1],2)) for s,a in am.items()})
O['readings']={'A':(1440/f0,1440/mo),'B':(1440/f0,1440/(f0-mo)),'C':(1440/(f0+mo),1440/mo),'D':(2*1440/f0,1440/mo)}; say('5. readings (spin, orbit, ratio):',{k:(round(a,2),round(b,2),round(a/b,2)) for k,(a,b) in O['readings'].items()})
json.dump(O,open(R+'b_clock.json','w'),indent=1); say('RESULT b_clock',len(O))
