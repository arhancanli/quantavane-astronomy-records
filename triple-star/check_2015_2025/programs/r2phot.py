# own photometry: normalise per camera, band and season outside eclipses; visits = same camera, gaps < 0.03 d; visit error from the real scatter of quiet visits of that camera
from r2load import load; from r2model import *
def season(t): return np.floor((t-150)/365.25).astype(int)
def model_mean(t,kw={},nper=6,lst=('1','1cut','1ld','1lin')):
    """published prediction: the best samples of the four published chains (weights exp(-chi2/2) as in the note), equal vote per chain"""
    M=[];W=[]
    for v in lst:
        z=np.load('top_%s.npz'%v); w=np.exp(-.5*(z['c'][:nper]-z['c'][0])); w/=w.sum()
        for q,a in zip(z['X'][:nper],w):
            if a<.03: continue
            M.append(dips(pars(q),t,**kw)); W.append(a)
    M=np.array(M); W=np.array(W); W/=W.sum(); m=W@M; return m,np.sqrt(W@(M-m)**2)
def frames(name,M=None,bad=None):
    s=load(name); t=s['t']; cb=np.array([a+b for a,b in zip(s['cam'],s['b'])]); s['cb']=cb; y=np.full(len(t),np.nan); sd=np.full(len(t),np.nan); p=np.abs(inph(t)); q=(p>.12)&(np.abs(p-PI/2)>.12)
    if M is not None: q&=M>-3e-4
    if bad is not None: q&=~bad
    for c in np.unique(cb):
        for k in np.unique(season(t[cb==c])):
            j=(cb==c)&(season(t)==k); g=j&q
            if g.sum()<20: g=(cb==c)&q&(np.abs(t-np.median(t[j]))<400)
            if g.sum()<20: continue
            m=np.median(s['f'][g]); y[j]=s['f'][j]/m-1; sd[j]=1.4826*np.median(np.abs(s['f'][g]/m-1))
    s['y']=y; s['sd']=sd; s['quiet']=q; return s
def visits(s,M,extra=()):
    ok=np.isfinite(s['y'])&(np.abs(s['y'])<.5); r=np.where(ok)[0]; r=r[np.lexsort((s['t'][r],s['cb'][r]))]; new=np.ones(len(r),bool); new[1:]=(s['cb'][r][1:]!=s['cb'][r][:-1])|(np.diff(s['t'][r])>.03); g=np.cumsum(new)-1; n=g.max()+1; V={}
    cnt=np.bincount(g); w=1/s['sd'][r]**2; W=np.bincount(g,w); av=lambda x:np.bincount(g,w*x)/W; V['t']=av(s['t'][r]); V['y']=av(s['y'][r]); V['M']=av(M[r]); V['n']=cnt; V['o']=av(ordinary(s['t'][r])); V['cb']=s['cb'][r][new]; V['id']=g; V['r']=r; V['quiet']=np.bincount(g,s['quiet'][r]*1.)==cnt; V['e0']=W**-.5; V['e']=V['e0'].copy()
    for x in extra: V[x]=av(extra[x][r])
    # real scatter of quiet visits, camera by camera: e^2 = e0^2 + floor^2 (robust)
    for c in np.unique(V['cb']):
        j=V['cb']==c; q=j&V['quiet']; z=V['y'][q]-np.median(V['y'][q]) if q.sum()>10 else np.array([0.]); s2=(1.4826*np.median(np.abs(z)))**2; f=max(0,s2-np.median(V['e0'][q]**2)) if q.sum()>10 else 1e-4; V['e'][j]=np.hypot(V['e0'][j],f**.5)
    return V
def fit(V,M=None,sel=None,ord_free=True,cams=True):
    M=V['M'] if M is None else M; k=np.ones(len(V['t']),bool) if sel is None else sel; cols=[M[k]]+([V['o'][k]] if ord_free else [])
    cols+=[(V['cb'][k]==c)*1. for c in np.unique(V['cb'][k])] if cams else [np.ones(k.sum())]; X=np.array(cols).T/V['e'][k][:,None]; Y=V['y'][k]/V['e'][k]; C=np.linalg.pinv(X.T@X); b=C@(X.T@Y); res=Y-X@b; return b[0],C[0,0]**.5,(b[1],C[1,1]**.5) if ord_free else None,(res@res)/(k.sum()-X.shape[1]),res,k
