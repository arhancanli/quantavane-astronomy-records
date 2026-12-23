import sys,numpy as np
L=[l.split(None,7) for l in open(sys.argv[1])]; x=np.array([float(l[0]) for l in L]); e=np.array([float(l[1]) for l in L]); R=np.array([float(l[4]) for l in L]); Po=np.array([float(l[3]) for l in L]); w=np.array([l[7].strip() for l in L]); ok=np.array([a.startswith('ok') for a in w]); xr=np.array([float(a.split()[1]) if a.startswith('ok') else np.nan for a in w])
print('n',len(x),'found',ok.sum())
for a,b in((-.6,-.4),(-.4,-.25),(-.25,-.15),(-.15,-.05),(-.05,.05),(.05,.15),(.15,.3),(.3,.45)):
    m=(x>=a)&(x<b); q=ok[m].mean(); print('x %.2f..%.2f n %d found %.2f+-%.2f'%(a,b,m.sum(),q,(q*(1-q)/m.sum())**.5),'| lost:',{k:int((np.array([v.split()[0] if not v.startswith(('no','wrong','freq','too')) else v for v in w[m]])==k).sum()) for k in('no second peak','too close','BIC','weak','wrong period','frequency rule')})
for a,b in((0,.2),(.2,.4),(.4,.6)): m=(e>=a)&(e<b); print('e %.1f-%.1f: below wall found %.2f (n %d), above %.2f (n %d)'%(a,b,ok[m&(x<-.05)].mean(),(m&(x<-.05)).sum(),ok[m&(x>.05)].mean(),(m&(x>.05)).sum()))
for a,b in((1.3,2),(2,3),(3,4),(4,6),(6,9),(9,15),(15,40)): m=(R>=a)&(R<b); print('ratio %g-%g found %.2f n %d'%(a,b,ok[m].mean(),m.sum()),end='; ')
j=ok; print('\nerror of recovered x: median %.3f, spread %.3f, moved from below -0.05 to above 0.0: %d of %d'%(np.nanmedian(xr[j]-x[j]),1.4826*np.nanmedian(abs(xr[j]-x[j])),((x<-.05)&(xr>0)).sum(),(ok&(x<-.05)).sum()))
