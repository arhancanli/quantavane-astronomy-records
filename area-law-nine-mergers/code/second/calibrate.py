# calibration with WAVEFORM endings: SEOBNRv4 signal; after the peak its tone is changed at once into the tone of a hole whose area has not grown (own decay, own frequency), real off-source noise.
# calibrate.py START N   -> simulates and scores. 'twin': same height at the peak as the relativity signal; 'match': ring from START on as loud as measured
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from cal import *; from before import bank_at,XG
os.nice(10); x=float(sys.argv[1]); N=int(sys.argv[2]); lA,ph=bank_at(.8,0.); AF=.686; EF=.9525; print('START',sys.argv,time.ctime(),flush=True)
W={'G':('rel',None,'match'),'N0t':(0.,0.,'twin'),'N3t':(0.,.28,'twin'),'N7t':(0.,.686,'twin'),'N0m':(0.,0.,'match'),'N3m':(0.,.28,'match'),'N7m':(0.,.686,'match')}
S={t:[] for t in W}; Z=np.load(D+'/ring/data.npz'); kd='loud'; rl={t:0 for t in W}
for n in N9:
    p,d,r=setup(n,x); rng=np.random.default_rng([11,sum(map(ord,n)),int(x)]); bank=noisebank(d,r,N,rng); M=p['M']; Mf=EF*M; at=np.log(M**2*(1+.64)/1.8**2); lG=np.log(Mf**2*(1+s1(AF))/2); f0,u0,_=ftau(lG,AF); R2,_=loud(r); rho2=max(R2.sum()-4,1.); share=np.clip(p['snr']**2/(p['snr']**2).sum(),.1,.9); rm=np.sqrt(rho2*share)
    def shape(i,lnA,sp,f):
        a=r.t0[i]; t,_=d[i].cut(a,a+r.dur); s=t-p['tp'][i]; u=s/(M*MS); f1,u1,_=(f0,u0,0) if lnA is None else ftau(lnA,sp); s=np.maximum(s,0); return d[i].Li(len(t))@(np.exp(np.interp(u,XG,lA,right=-30)-s*(1/u1-1/u0))*np.cos(np.interp(u,XG,ph)*SG+2*np.pi*(f1-f0)*s+f))
    SG=np.sign(np.interp(5.,XG,ph)-np.interp(-5.,XG,ph))
    a=smooth(p['a40'],p['w40']); med=np.median(a); a0=a-med+at; sh=np.round(np.clip(-(rng.choice(a,N)-med),-.5,.5)/DY).astype(int)
    for t,(y,sp,am) in W.items():
        lnA=None if y=='rel' else at+y; phi=rng.uniform(0,2*np.pi,(2,N)); yy=[]; tot=0
        for i in (0,1):
            c,s=shape(i,lnA,sp,0.),shape(i,lnA,sp,np.pi/2); g=np.cos(phi[i])[:,None]*c+np.sin(phi[i])[:,None]*s; k=rm[i]
            if am=='twin': k=k*np.sqrt((c**2).sum()+(s**2).sum())/np.sqrt((shape(i,None,0,0.)**2).sum()+(shape(i,None,0,np.pi/2)**2).sum())
            g*=k/np.sqrt((g**2).sum(1))[:,None]; tot+=k*k; yy.append(bank[i][rng.permutation(N)]+g)
        rl[t]+=tot; Lk=np.empty((N,len(Y),len(SP)),np.float32)
        for b in range(0,N,200):
            L=r.like([v[b:b+200] for v in yy],kd)
            for u in np.unique(sh[b:b+200]): j=np.flatnonzero(sh[b:b+200]==u); Lk[b+j]=plane(L[j][:,np.clip(np.arange(len(LAW))+u,0,len(LAW)-1)],r.LA,a0,np.ones(len(a0)))
        S[t].append(Lk)
q,zb,zl=res(sum(Z[f'{x:g}_{kd}_{n}'].astype(float) for n in N9)); prog1={5.:(5.52,5.87),7.:(3.32,3.76),10.:(2.65,3.15),13.:(1.64,2.05)}[x]; C=6000; f=lambda v,z:(lambda p:'%.4f (%.2f)'%(p,sig(p)))((np.sum(v>=z)+.5)/(C+1)); print(f'== waveform endings, start {x:g}, n {N} per event: second program {pc(q)} z_B {zb:.2f} z_L {zl:.2f}; prog1 z_B, z_L {prog1}')
for t in W:
    rng=np.random.default_rng(4); I=[rng.integers(0,N,C) for _ in N9]; B=[];Lz=[];M_=[]
    for b in range(0,C,1000): a,c,l=res(sum(g[i[b:b+1000]] for g,i in zip(S[t],I)).astype(float)); B.append(c); Lz.append(l); M_.append(a[:,1])
    B,Lz,M_=map(np.concatenate,(B,Lz,M_)); lo=[]
    for h in (0,1): J=[rng.integers(h*N//2,(h+1)*N//2,2000) for _ in N9]; lo.append(zL(sum(g[i] for g,i in zip(S[t],J)).astype(float)).mean())
    six=[]
    if t=='N0t':
        for _ in range(40): K=[rng.choice(N,6,replace=False) for _ in N9]; v=zL(sum(g[k[rng.integers(0,6,200)]] for g,k in zip(S[t],K)).astype(float)); six.append((prog1[1]-v.mean())/(v.std()*1.07))
    print('  %-4s ring loudness %.1f: y %+.2f +- %.2f, z_B %.2f +- %.2f, z_L %.2f +- %.2f (halves %.2f %.2f); reach 1.64/2.33/3: z_B %s z_L %s | as high as the second program z_B %s z_L %s | as high as the first program z_B %s z_L %s'%(t,np.sqrt(rl[t]),M_.mean(),M_.std(),B.mean(),B.std(),Lz.mean(),Lz.std(),*lo,*['/'.join('%.3f'%np.mean(v>=c) for c in (1.645,2.326,3.)) for v in (B,Lz)],f(B,zb),f(Lz,zl),f(B,prog1[0]),f(Lz,prog1[1]))+('' if not six else ' | with only 6 signals per event the calibrated sigma would scatter: %.2f (16-84: %.2f to %.2f)'%tuple(np.quantile(six,[.5,.16,.84]))),flush=True)
print('RESULT',time.ctime())
