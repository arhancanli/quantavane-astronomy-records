import sys; sys.argv=['joint.py','1']; exec(open('code/joint.py').read().split("if __name__=='__main__':\n    n=int")[0])
def dip(d,c,fr):
    t=np.arange(c-.62,c+.62,1/480.); f=flux(d,t,1); k=np.nonzero(f<-2e-4)[0]
    return (np.nan,)*4+(0.,) if not len(k) else (t[f.argmin()],t[k[0]],t[k[-1]],np.average(t[f<.5*f.min()]),-f.min())
rng=np.random.default_rng(9); ALL={}; LAB=[('4 Jan',True,4),('5 Mar',True,5),('6 Jun',True,6)]
for v in ('','cut','ld','lin'):
    Z=np.load(f'data/chain_1{v}.npz'); C,L=Z['C'],Z['L']; n=len(C)//2; X=C[n:].reshape(-1,C.shape[2]); X=X[rng.choice(len(X),300)]; print('variant',v or 'base','max lnp %.1f'%L.max(),'dOm deg %.0f+-%.0f'%(np.degrees(np.median(X[:,14])),np.degrees(X[:,14].std())),'MC %.2f RC %.2f RA %.2f cosi %.4f'%tuple(np.median(X[:,[4,3,2,9]],0)))
    for nm,fr,k in LAB:
        A=np.array([dip(d,4103.46+k*d['P']+(d['T']+13*d['P']-4103.46),fr) for d in map(setup,X)]); ALL.setdefault(nm,[]).append(A); q=np.nanpercentile(A,[16,50,84],axis=0); print('   ',nm,'min %.3f (%.3f..%.3f) start %.3f end %.3f centre %.3f depth%% %.1f (%.1f..%.1f)'%(q[1][0],q[0][0],q[2][0],q[1][1],q[1][2],q[1][3],*(100*q[[1,0,2],4])))
    # behind conjunction in Feb 2027
    B=[]
    for d in map(setup,X[:120]):
        g=np.linspace(4451-3,4451+3,600); x,y,z=sky(d,g,1); k=np.nonzero(np.diff(np.sign(x))!=0)[0]
        if len(k) and z[k[0]]<0: B.append(dip(d,g[k[0]],False))
    B=np.array(B); q=np.nanpercentile(B,[16,50,84],axis=0); print('    behind Feb: min %.3f (%.3f..%.3f) depth%% %.2f (%.2f..%.2f)'%(q[1][0],q[0][0],q[2][0],*(100*q[[1,0,2],4])))
    if v=='': base=X
out={}
print('ALL VARIANTS TOGETHER')
for nm,_,_ in LAB:
    A=np.concatenate(ALL[nm]); q=np.nanpercentile(A,[2.5,16,50,84,97.5],axis=0); s=np.nanstd(A,0); print(nm,'min %.3f+-%.3f start %.3f+-%.3f end %.3f+-%.3f depth%%'%(q[2][0],s[0],q[2][1],s[1],q[2][2],s[2]),np.round(100*q[:,4],1)); out[nm[2:]+' 2027']=(q[2][1],q[2][0],q[2][2])
json.dump(out,open('data/predict.json','w'))
A=[]
for x in base: y=x.copy(); y[14]=0; d=setup(y); A.append(dip(d,d['T']+17*d['P'],True))
print('January if exactly coplanar on the sky: min %.3f depth%% %.1f'%tuple(np.nanmedian(np.array(A),0)[[0,4]]))
# chance of two random dips
cov=np.concatenate([np.unique(np.floor(load('421256472',s)['t']/.05))*.05 for s in SECS]); N=400000; a=rng.choice(cov,N); b=rng.choice(cov,N); P=77.692;sP=.1026; Tc=914.47
def offs(t): k=np.round((t-Tc)/P); return np.abs(t-Tc-k*P),np.hypot(4.4*0+1.35,np.abs(k)*sP)
o1,s1=offs(a);o2,s2=offs(b); w1=o1<np.maximum(2*s1,1.5); w2=o2<np.maximum(2*s2,1.5); D=np.abs(a-b); kk=np.round(D/P); com=(kk>0)&(np.abs(D-kk*P)<2*kk*sP+.35); 
o1b=np.abs((a-Tc+4.1*0+P/2)%P-P/2)<2*4.5; o2b=np.abs((b-Tc+P/2)%P-P/2)<2*5.6
print('covered days %.0f'%(len(cov)*.05),'chance: both dips in the frozen window %.4f; both within 2 sigma of Gaia with its proper error %.3f; same + spacing a whole number of Gaia periods %.4f'%(np.mean(w1&w2),np.mean(o1b&o2b),np.mean(o1b&o2b&com)))
# ... and with no missing dip in the covered data
from bisect import bisect
cs=np.sort(cov); i=np.nonzero(o1b&o2b&com&(D>5))[0][:3000]; ok=0
for j in i:
    p=(b[j]-a[j])/np.round((b[j]-a[j])/P); q=a[j]+p*np.arange(-35,36); q=q[(np.abs(q-a[j])>.3)&(np.abs(q-b[j])>.3)]; near=np.array([cs[min(max(bisect(cs,y)-1,0),len(cs)-1)] for y in q]); ok+=not np.any(np.abs(near-q)<.15)
print('... and no missing dip: %.5f'%(np.mean(o1b&o2b&com)*ok/max(len(i),1)))
A=np.concatenate(ALL['4 Jan']); print('January: chance depth below 1%%: %.2f, below 2%%: %.2f; per variant below 1%%: %s'%(np.mean(A[:,4]<.01),np.mean(A[:,4]<.02),[round(float(np.mean(a[:,4]<.01)),2) for a in ALL['4 Jan']]))
C2=np.array([ (setup(x)['T'],setup(x)['P']) for x in base]); print('T,P sd',C2.mean(0),C2.std(0))
