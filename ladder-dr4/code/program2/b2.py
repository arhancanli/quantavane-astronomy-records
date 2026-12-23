# (b) bright red giants against faint members, Cantat-Gaudin 2020 members
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib2 import *
from scipy.optimize import minimize
from scipy.special import gammaln
W=list(csv.DictReader(open(D+'cg_want.csv')))
def load(dr):
    B={}
    for f in sorted(glob.glob(D+f'g/cg{dr}_*.csv')):
        for r in csv.DictReader(open(f)): B.setdefault(r['dr2_source_id'],[]).append(r)
    out=[]; miss=0
    for w in W:
        c=[r for r in B.get(w['dr2'],[]) if abs(F(r['gmag'])-F(w['g']))<.4]
        if not c: miss+=w['dr2'] not in B; continue
        r=min(c,key=lambda r:abs(F(r['gmag'])-F(w['g']))+F(r['ad23'])/1000+(F(r.get('ad34') or 0))/1000); out.append(dict(r,cluster=w['cluster']))
    p=corr4(out) if dr==4 else corr3(out); g=col(out,'gof'); k=np.isfinite(p)&(g<5 if dr==4 else col(out,'ruwe')<1.4)
    if dr==4: k&=np.array([r['unrel']=='false' and r['astro_pipeline']=='3' and r['astrometry_origin']=='all_source_astrometry' for r in out])
    return [dict(r,p=x) for r,x,o in zip(out,p,k) if o],miss
def diffs(dr,flo=13.5,fhi=17.):
    R,miss=load(dr); by={}; [by.setdefault(r['cluster'],[]).append(r) for r in R]; out=[]
    for c,L in by.items():
        g=col(L,'gmag'); p=np.array([r['p'] for r in L]); e=1.1*col(L,'parallax_error'); f=(g>flo)&(g<fhi)
        if f.sum()<10: continue
        for _ in range(4):
            q=p[f]; m=np.median(q); s=np.hypot(e,.005*m*m); f=f&(np.abs(p-m)<3.5*np.maximum(s,1.4826*np.median(np.abs(q-m))/1.5))
        s=np.hypot(e,.005*np.median(p[f])**2); w=s**-2*f; m=(w@p)/w.sum(); em=w.sum()**-.5
        if m<.2: continue
        for r,x,ee,gg in zip(L,p,s,g):
            if gg<11.5: out.append((c,gg,F(r['bp_rp']),x-m,math.hypot(ee,em),r))
        by[c]=(L,w/w.sum())
    return out,by,miss
def tfit(d,e,w):
    def nll(q):
        m,ls,ln=q; nu=1.5+np.exp(np.clip(ln,-5,5)); s2=e**2+np.exp(2*ls); u=(d-m)**2/s2
        return -np.sum(w*(gammaln((nu+1)/2)-gammaln(nu/2)-.5*np.log(nu*np.pi*s2)-(nu+1)/2*np.log1p(u/nu)))
    return minimize(nll,[np.median(d),-4.5,1.],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-6,maxiter=3000)).x
def est(d,e,cl,w=None):
    w=np.ones(len(d)) if w is None else w*len(d)/w.sum(); q=tfit(d,e,w); u=sorted(set(cl)); rng=np.random.default_rng(3); G=min(20,len(u)); grp=dict(zip(u,rng.permutation(np.arange(len(u))%G))); g=np.array([grp[c] for c in cl])
    J=np.array([tfit(d[g!=k],e[g!=k],w[g!=k])[0] for k in range(G)]); return 1000*q[0],1000*math.sqrt((G-1)/G*np.sum((J-J.mean())**2)),1000*np.exp(q[1]),1.5+np.exp(np.clip(q[2],-5,5)),1000*np.average(d,weights=w/e**2*(np.abs(d-q[0])<3.5*e))
def run(dr,box=(6,10.8,1.,2.2),flo=13.5,fhi=17.,wt=None,sel=None,lab='',hide=None):
    out,by,miss=run.c.get((dr,flo,fhi)) or diffs(dr,flo,fhi); run.c[(dr,flo,fhi)]=(out,by,miss)
    X=[o for o in out if box[0]<=o[1]<box[1] and box[2]<=o[2]<=box[3] and (sel is None or sel(o))]
    if len(X)<8: print(lab,'too few',len(X)); return None
    cl=[o[0] for o in X]; g,c,d,e=(np.array([o[k] for o in X]) for k in(1,2,3,4)); w=None if wt is None else wt(g,c); r=est(d,e,cl,w); hide=(dr==4 and not OPEN) if hide is None else hide
    print(f"DR{dr} {lab:40s} stars {len(X):4d} clusters {len(set(cl)):3d} "+('hidden' if hide else f'shift {r[0]:+5.1f}  weighted mean {r[4]:+5.1f}')+f' +- {r[1]:.1f}  extra scatter {r[2]:.0f} nu {r[3]:.1f}'); return r,X,by,miss,w
run.c={}
def cephw(g,c):
    from c2 import S4,T21
    S=[S4[t['name']] for t in T21 if not t['bad'] and S4.get(t['name'])]; G,C=col(S,'gmag'),col(S,'bp_rp'); k=lambda a,b:np.exp(-.5*((g[:,None]-a[None])/.5)**2-.5*((c[:,None]-b[None])/.15)**2).mean(1)
    w=k(G,C)/k(g,c); return np.minimum(w,8*np.median(w))
def esaerr(X,by,w):
    w=np.ones(len(X)) if w is None else w; w=w/w.sum(); A=[];Q=[]
    for o,v in zip(X,w): A.append(o[5]); Q.append(v)
    cw={}; [cw.__setitem__(o[0],cw.get(o[0],0)+v) for o,v in zip(X,w)]
    for c,v in cw.items():
        L,u=by[c]
        for r,x in zip(L,u):
            if x>0: A.append(r); Q.append(-v*x)
    return 1000*math.sqrt(calcZ(col(A,'gmag'),cc4(A),col(A,'ra'),col(A,'dec'),W=np.array(Q)[:,None],nargout=3)[2][0,0])
if __name__=='__main__':
    for dr in (3,4):
        if len(glob.glob(D+f'g/cg{dr}_*.csv'))<3: print('no data DR',dr); continue
        r=run(dr,lab='PRIMARY box'); print('   not matched in the archive:',r[3]); 
        if dr==4: print(f'   formal ESA error of the mean correction difference {esaerr(r[1],r[2],None):.2f} uas')
        q=run(dr,wt=cephw,lab='PRIMARY weighted like the Cepheids')
        if dr==4: print(f'   formal ESA error, weighted: {esaerr(q[1],q[2],q[4]):.2f} uas')
        for b,l in (((6,8.5,1,2.2),'G 6 to 8.5'),((8.5,9.7,1,2.2),'G 8.5 to 9.7'),((9.7,10.8,1,2.2),'G 9.7 to 10.8'),((6,10.5,2.,2.6),'very red 2.0 to 2.6'),((6,10.8,1.4,2.2),'colour 1.4 to 2.2'),((6,10.8,1.,1.4),'colour 1.0 to 1.4'),((6,10.8,-.5,.6),'blue')): run(dr,b,lab=l)
        run(dr,flo=14.5,lab='reference 14.5 to 17'); run(dr,sel=lambda o:abs(F(o[5]['gof']))<3,lab='gof below 3'); run(dr,sel=lambda o:o[5]['source_id'] and F(o[5]['parallax'])<.6,lab='parallax < 0.6'); run(dr,sel=lambda o:F(o[5]['parallax'])>=.6,lab='parallax >= 0.6')
