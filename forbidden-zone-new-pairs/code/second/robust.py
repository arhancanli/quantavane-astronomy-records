# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# attacks 1, 3, 4, 6: conditional score of heavy events under other choices; zone against no gap, against the smooth pairing fit, against the soft-edged zone; leave-one-out
import sys; from pop import *
ND=int(sys.argv[1]); T0=1396417050; T=events(NEWC); M={n:load(n,ND) for n in('gap_spin','gap','nogap','pairing','cutoff_no231123')}; I0=Inj(T0,9e9); C0=Cond(I0); kd,d=M['nogap']
def H1(C): return np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0)
def get(thr,pe2=False,far=1.,spin=False):
    rng=np.random.default_rng(1); L=[];N=[]
    for n,p,c in T:
        if p['mass_1_source']['best']<thr or p['far']['best']>far: continue
        m1,m2,z,ch,src=samples(n,p,rng,4000); f=W_+f'pe2/{n}.npz'
        if pe2 and os.path.exists(f): a=np.load(f); m1,m2,z,ch=np.maximum(a['m1'],a['m2']).astype(float),np.minimum(a['m1'],a['m2']).astype(float),a['z'].astype(float),a['chi'].astype(float); s=rng.permutation(len(m1))[:4000]; m1,m2,z,ch=m1[s],m2[s],z[s],ch[s]
        w=np.ones(len(m1)) if not spin else np.exp(-.5*((ch-.03)/.15)**2)/np.clip(np.interp(np.abs(ch),[0,.2,.4,.6,.8,1],[1.9,1.4,.75,.3,.06,.01]),.01,9)
        L.append((m1,m2,z,w/w.mean())); N.append(n)
    return Dat(L),N
def go(lab,D,N,C,h,loo=False):
    S={n:scoreC(k,dd,range(ND),D,C,h)[1].astype(float) for n,(k,dd) in M.items()}; t={n:lme(s.sum(1)) for n,s in S.items()}; print('%-42s n=%d | zone(spin fit)-nogap %.2f zone-nogap %.2f | zone-pairing %.2f | cutoff-pairing(both without GW231123) %.2f | pairing-nogap %.2f'%(lab,len(N),t['gap_spin']-t['nogap'],t['gap']-t['nogap'],t['gap']-t['pairing'],t['cutoff_no231123']-t['pairing'],t['pairing']-t['nogap']),flush=True)
    if loo:
        A=[]; 
        for j in range(len(N)): q={n:lme(s.sum(1)-s[:,j]) for n,s in S.items()}; A.append((q['gap']-q['nogap'],q['gap']-q['pairing']))
        A=np.array(A); i=np.argsort(A[:,0]); print('  leave one out: zone-nogap %.2f to %.2f (least without %s, most without %s); zone-pairing %.2f to %.2f (%s, %s)'%(A[:,0].min(),A[:,0].max(),N[i[0]],N[i[-1]],A[:,1].min(),A[:,1].max(),N[A[:,1].argmin()],N[A[:,1].argmax()]),flush=True)
        two=A[:,0]; b=[N[i[0]],N[i[1]],N[i[2]]]; k=[j for j in range(len(N)) if N[j] not in b]; q={n:lme(s[:,k].sum(1)) for n,s in S.items()}; print('  without the three most telling (%s): zone-nogap %.2f zone-pairing %.2f'%(b,q['gap']-q['nogap'],q['gap']-q['pairing']))
        np.savez(S_+'heavy_ln.npz',names=N,**{n:s for n,s in S.items()})
h=H1(C0); D,N=get(44); go('main',D,N,C0,h,True)
for thr in (38,50,55,60): D_,N_=get(thr); go(f'listed heavier mass >= {thr}',D_,N_,C0,h)
D_,N_=get(44,pe2=True); go('other waveform for ten',D_,N_,C0,h); D_,N_=get(44,far=.25); go('false alarm <= 0.25 a year',D_,N_,C0,h); D_,N_=get(44,far=.01); go('false alarm <= 0.01 a year',D_,N_,C0,h); D_,N_=get(44,spin=True); go('spin prior replaced by a bell of 0.15',D_,N_,C0,h)
go('heavier mass flat in the logarithm',D,N,C0,1/np.exp(C0.g1)); go('heavier mass flat',D,N,C0,np.ones(len(C0.g1)))
for pw in (0.,2.5,5/3.): Cp=Cond(I0,power=pw) if pw else Cond(I0,power=1e-9); go('sensitivity Mc^%.1f'%pw,D,N,Cp,H1(Cp))
# tables in place of samples, with and without the jacobian slip
rng=np.random.default_rng(5)
for lab,jac in (('tables, weight as in the lane (m1 m2)',True),('tables, right weight for posterior medians',False)):
    L=[]; NN=[]
    for n,p,c in T:
        if p['mass_1_source']['best']<44: continue
        s=lambda k:(abs(p[k]['lower_error'])+abs(p[k]['upper_error']))/3.29/p[k]['best']; q=lambda k:p[k]['best']; s1,s2=s('mass_1_source'),s('mass_2_source'); sM=s('total_mass_source')*q('total_mass_source'); a1,a2=s1*q('mass_1_source'),s2*q('mass_2_source'); r=np.clip((sM**2-a1**2-a2**2)/2/a1/a2,-.95,.95); e=rng.normal(size=(2,4000)); x=q('mass_1_source')*np.exp(s1*e[0]); y=q('mass_2_source')*np.exp(s2*(r*e[0]+np.sqrt(1-r*r)*e[1])); L.append((np.clip(x,3,398),np.clip(y,3.01,398),np.zeros(4000),x*y/np.mean(x*y) if jac else np.ones(4000))); NN.append(n)
    go(lab,Dat(L),NN,C0,h)
# where the zone stands on the observed scale of the simulated catalogues
S=np.load(S_+'heavy_ln.npz'); ob=lme(S['gap'].sum(1))-lme(S['pairing'].sum(1)); on=lme(S['gap'].sum(1))-lme(S['nogap'].sum(1))
for t in('gap','pairing','nogap'): A=np.load(S_+f'need_{t}.npy')[:,1]; print('truth',t,'share of simulated catalogues (n=42) with zone/pairing <= observed %.2f: %.2f ; zone/no gap >= observed %.2f: %.2f'%(ob,(A[:,0]<=ob).mean(),on,(A[:,1]>=on).mean()))
print('RESULT robust done')
