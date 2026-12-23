"""series from IRSA rows (neoA, neoV), the frozen strict rule, and a listing. usage: judge.py list.csv rows.csv out.csv"""
import sys,csv,numpy as np,pickle; D0='collisions/'; csv.field_size_limit(10**9)
NE=22; T0=56630.0; H=182.62
def load(rows):
    X={}; 
    for r in csv.DictReader(open(rows)):
        if r['qual_frame'] in('0',''): continue
        f=lambda c: float(r[c]) if r[c] else np.nan
        X.setdefault(int(r['n']),[]).append((f('mjd'),f('w1mpro'),f('w2mpro'),f('ra'),f('dec'),f('w1mpro_allwise'),f('w2mpro_allwise'),any(c in 'DPHO' for c in r['cc_flags'][:2])))
    return {k:np.array(v,float) for k,v in X.items()}
def series(a):
    """half-years by gaps in time: list of (t, W1, e1, W2, e2, n)"""
    a=a[np.argsort(a[:,0])]; g=np.cumsum(np.r_[0,np.diff(a[:,0])>25]); out=[]
    for k in np.unique(g):
        x=a[g==k]
        for lo in range(0,int((x[-1,0]-x[0,0])//120)+1):
            y=x[(x[:,0]>=x[0,0]+120*lo)&(x[:,0]<x[0,0]+120*(lo+1))]; o=[y[:,0].mean() if len(y) else np.nan]
            for c in (1,2):
                v=y[np.isfinite(y[:,c]),c]
                if len(v)<3: o+=[np.nan,np.nan]
                else: q=np.percentile(v,[25,75]); o+=[np.median(v),1.253*max((q[1]-q[0])/1.35,.01)/np.sqrt(len(v))]
            if len(y): out.append(o+[len(y)])
    return np.array(out)
if __name__=='__main__':
    T=list(csv.DictReader(open(sys.argv[1]))); X=load(sys.argv[2]); np.set_printoptions(linewidth=220,precision=2,suppress=True)
    for n in sorted(X):
        if T[n].get('cls')=='known':
            s=series(X[n]); print(T[n]['id'],'rows',len(X[n]),'upper %.2f'%X[n][:,7].mean(),'aw',np.nanmedian(X[n][:,5]).round(2),np.nanmedian(X[n][:,6]).round(2)); print('  W1',s[:,1]); print('  W2',s[:,3])
