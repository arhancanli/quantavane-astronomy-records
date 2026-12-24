from r2phot import *; from r2bary import btjd; import csv
R=[r for f in('neo_out','neo_in') for r in csv.DictReader(open('wise/%s.csv'%f))]; seen=set(); Q=[]
for r in R:
    k=(r['mjd'],r['w1mpro'])
    if k not in seen: seen.add(k); Q.append(r)
F=lambda r,k:float(r[k]) if r.get(k) not in('','null',None) else np.nan
g=[r for r in Q if r['qual_frame']!='0' and F(r,'qi_fact')>0 and r['moon_masked'][:2]=='00' and F(r,'saa_sep')>0]; t=btjd(np.array([F(r,'mjd') for r in g]),216.84147,-82.49878); o=np.argsort(t); t=t[o]; g=[g[i] for i in o]; print('rows',len(R),'distinct',len(Q),'good',len(g)); M,sM=model_mean(t); od=ordinary(t); ep=np.round((t-455.6)/182.5); q=(np.abs(inph(t))>.12)&(M>-3e-4)
Y={};SD=dict(w1mpro=.0175,w2mpro=.0275)
for b in SD:
    f=10**(-.4*np.array([F(r,b) for r in g])); y=f*0
    for e in np.unique(ep): j=ep==e; y[j]=f[j]/np.nanmedian(f[j&q])-1
    Y[b]=y
def amp(y,sd,M,k): # size of extra dips + ordinary + one constant per epoch
    k=k&np.isfinite(y)&(np.abs(y)<6*sd+.05); X=np.array([M[k],od[k]]+[(ep[k]==e)*1. for e in np.unique(ep[k])]).T; C=np.linalg.pinv(X.T@X); b=C@(X.T@y[k]); return b[0],sd*C[0,0]**.5,b[1],sd*C[1,1]**.5
al=np.ones(len(t),bool); print('exposures in the predicted dip',(M<-.002).sum()); res={}
for b in SD: a=amp(Y[b],SD[b],M,al); res[b]=a; print(b,'A %.2f+-%.2f (%.1f sigma) B %.2f+-%.2f'%(a[0],a[1],a[0]/a[1],a[2],a[3]))
w=[1/res[b][1]**2 for b in SD]; A=sum(res[b][0]*x for b,x in zip(SD,w))/sum(w); print('joined A %.2f+-%.2f (%.1f sigma)'%(A,sum(w)**-.5,A*sum(w)**.5))
j=(ep==0)&(np.abs(t-455.8)<1.6); 
for i in np.where(j)[0]: print('  %.3f W1 %+.4f W2 %+.4f pred %+.4f ord %+.4f'%(t[i],Y['w1mpro'][i],Y['w2mpro'][i],M[i],od[i]))
d=pars(np.load('top_1.npz')['X'][0]); Z=[]
for x in np.arange(2,75.6,.25):
    m=dips(d,t,dT=x)
    if (m**2).sum()<.0008: continue
    r=[amp(Y[b],SD[b],m,al) for b in SD]; ww=[1/a[1]**2 for a in r]; Z.append((x,sum(a[0]*v for a,v in zip(r,ww))/sum(ww)**.5))
Z=np.array(Z); print("as high as 4.0:",int((Z[:,1]>=3.99).sum())); print('wrong clocks with enough exposures %d: sd %.2f max %.2f at %.1f d'%(len(Z),Z[:,1].std(),Z[:,1].max(),Z[Z[:,1].argmax(),0]))
C=[]
for x in np.arange(-.5,.51,.05): m=dips(d,t,dT=x); r=[amp(Y[b],SD[b],m,al) for b in SD]; ww=[1/a[1]**2 for a in r]; C.append(round(sum(a[0]*v for a,v in zip(r,ww))/sum(ww)**.5,1))
print('clock moved -0.5..0.5 d by 0.05: sigma',C); np.savez('wise/w.npz',t=t,w1=Y['w1mpro'],w2=Y['w2mpro'],M=M,ep=ep)
