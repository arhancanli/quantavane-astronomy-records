"""Visit by visit: the same weights on the spectra of program 1 (three versions), 2, 3 and of the deposit. Opened only after third_firstrun.json was written."""
import os,sys,json,pickle,csv; C2=os.path.dirname(os.path.abspath(__file__))+'/'; sys.dont_write_bytecode=True; sys.path[:0]=[C2,C2+'../code/']; os.chdir(C2+'..')
import numpy as np, ry3_fit as F, ry3_run as R, rocky_second as S2
V,ld,sig=pickle.load(open(C2+'prep.pkl','rb')); WL=R.WL; VI=F.VIS
# spectra of program 3
D3={};s3={}
for c in range(35):
    lab,x,C,*_=F.depths(V,[d['y'][:,c] for d in V])
    for i,l in enumerate(lab): D3.setdefault(l,np.zeros(35))[c]=x[i]; s3.setdefault(l,np.zeros(35))[c]=C[i,i]**.5
D2={(v,p):r for v in VI for p in (4,1) for r in [S2.colour(v,p)] if r is not None}
sp={'P3':D3,'P2':{k:v[0] for k,v in D2.items()}}; se={'P3':s3,'P2':{k:v[1] for k,v in D2.items()}}
for tag,f in (('P1','fit_10'),('P1short','fit_local'),('P1nocm','fit_nocm')):
    q=np.load(f'data/{f}.npz',allow_pickle=True); lb=[(str(v),4) for v in q['e']]+[(str(v),1) for v in q['b']]; sp[tag]={l:q['D'][:,i] for i,l in enumerate(lb)}; se[tag]={l:np.sqrt(q['C'][:,i,i]) for i,l in enumerate(lb)}
J={}
for r in csv.DictReader(open('refs/zen/jim/data/transmission_spectra.csv')):
    if r['target'].strip()=='TRAPPIST-1 e': J.setdefault((r['visit'][2:7]+r['visit'][-3:],4),[]).append((float(r['lo_um']),float(r['hi_um']),float(r['depth_ppm']),float(r['sigma_ppm'])))
JD={k:np.array(v) for k,v in J.items()}; print('deposit visits',len(JD),'channels',{len(v) for v in JD.values()},JD[('01331001',4)][:3,:2].tolist())
def dep(k,T,sigw):   # template on the deposit's own channels
    q=JD[k]; q=q[(q[:,0]>1.64)&(q[:,1]<5.16)]; m=(q[:,0]+q[:,1])/2; TT=np.array([T[(WL>a)&(WL<b)].mean() for a,b in q[:,:2]]); return float(F.weights(TT,m,np.maximum(q[:,3],1.))@q[:,2])
out={}; rs=np.random.default_rng(3)
def boot(a,b): n=len(a); z=[np.corrcoef(a[i],b[i])[0,1] for i in (rs.integers(0,n,n) for _ in range(2000)) if len(set(i))>3]; return np.nanstd(z)
for n in (R.CH,R.CO):
    w=F.weights(R.TT[n],WL,sig); A={t:{k:float(w@d) for k,d in q.items()} for t,q in sp.items()}; Se={t:{k:float(np.sqrt((w**2)@(d**2))) for k,d in q.items()} for t,q in se.items()}; A['DEP']={k:dep(k,R.TT[n],sig) for k in JD}; j=json.load(open(C2+'third.json'))['%s|%g|%g|main'%n]; A['P3L']={tuple(l):x for l,x in zip(j['lab'],j['x'])}; Se['P3L']={tuple(l):j['C'][i][i]**.5 for i,l in enumerate(j['lab'])}
    out['%s|%g|%g'%n]={t:{f'{k[0]}|{k[1]}':x for k,x in q.items()} for t,q in A.items()}; T=['P3L','P3','P1','P1short','P1nocm','P2','DEP']
    print('=====',n); print('visit     '+''.join('%9s'%t for t in T)+'   formal errors P3L P1 P2')
    for v in VI: print(v,' '.join('%+8.2f'%A[t][(v,4)] if (v,4) in A[t] else '     ---' for t in T),'  ',' '.join('%.2f'%Se[t].get((v,4),np.nan) for t in ('P3L','P1','P2')))
    for p,nmn in ((4,'e'),(1,'b')):
        print('correlations planet',nmn)
        for a in T:
            if (VI[-1],p) not in A[a]: continue
            row=[]
            for b in T:
                ks=[k for k in A[a] if k in A[b] and k[1]==p]
                if len(ks)<5: continue
                x,y=np.array([A[a][k] for k in ks]),np.array([A[b][k] for k in ks]); row.append('%s %+.2f(%.2f)'%(b,np.corrcoef(x,y)[0,1],boot(x,y) if a!=b else 0))
            print('  %-8s'%a,' '.join(row))
    for t in T:
        e=np.array([A[t][(v,4)] for v in VI if (v,4) in A[t]]); o=np.array([v.startswith('01331') for v in VI if (v,4) in A[t]]); f=lambda x:'%+.2f+-%.2f'%(x.mean(),x.std(ddof=1)/len(x)**.5); print('  plain mean of visits %-8s old %s  new %s  scatter new %.2f'%(t,f(e[o]),f(e[~o]),e[~o].std(ddof=1)))
json.dump(dict(A=out,spec={t:{f'{k[0]}|{k[1]}':[float(x) for x in d] for k,d in q.items()} for t,q in sp.items()},err={t:{f'{k[0]}|{k[1]}':[float(x) for x in d] for k,d in q.items()} for t,q in se.items()}),open(C2+'compare.json','w')); print('RESULT comparison')
