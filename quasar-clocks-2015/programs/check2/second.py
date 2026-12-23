"""Second program, written apart from the first: own reading of the red curves, plain least squares on 30-day medians, no noise model, null = phases shuffled and ephemerides swapped between objects.
usage: second.py sets  (G = candidates, Q = matched quasars)"""
import sys,json,re,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.image as mi
T=[l.rstrip('\n').split('\t') for l in open('data/graham15.tsv')]; T=[(int(r[0]),r[1].strip(),float(r[6])) for r in T if r[0].strip().isdigit()]
lab=[]
for l in open('code/bhp_axes.txt'):
    w=l.strip().split('|'); lab+=[(w[0],i,list(map(float,w[2*i+2].split(',')))) for i in range((len(w)-1)//2)]
def frame(im):
    g=im[...,:3].max(2)<.2; H=np.where(g[:,90:400].mean(1)>.98)[0]; H=H[np.r_[True,np.diff(H)>3]]; return H
def curve(j):
    pg,i,(m0,xr,yt,yb)=lab[j]; im=mi.imread(f'data/g15fig/{pg}_0.png'); H=frame(im); top,bot=H[2*(i//2)],H[2*(i//2)+1]; g=im[top+4:bot-3,:,:3].max(2)<.2; V=np.where(g.mean(0)>.97)[0]; V=V[np.r_[True,np.diff(V)>3]]; l,r=V[2*(i%2)],V[2*(i%2)+1]
    s=im[top+2:bot-1,l+2:r-1]; red=(s[...,0]>.6)&(s[...,1]<.55)&(s[...,2]<.55); X=[];Y=[]
    for c in range(red.shape[1]):
        q=np.where(red[:,c])[0]
        if len(q) and np.ptp(q)<14: X.append(m0+(c+2+.5)/(r-l)*xr); Y.append(yt+(q.mean()+2+.5)/(bot-top)*(yb-yt))
    X,Y=np.array(X),np.array(Y); P0=T[j][2]; best=None
    for P in P0*np.linspace(.85,1.32,95):
        a=2*np.pi*X/P; H_=np.c_[np.ones(len(X)),np.cos(a),np.sin(a)]; w=np.ones(len(X))
        for _ in range(4): p=np.linalg.lstsq(H_*w[:,None],Y*w,rcond=None)[0]; e=abs(Y-H_@p); w=1/np.sqrt(1+(e/(.012*(yb-yt)))**2)
        c=(np.log1p((e/(.012*(yb-yt)))**2)).sum()
        if best is None or c<best[0]: best=(c,P,p)
    _,P,p=best; return P,(np.arctan2(-p[2],-p[1])/(2*np.pi)*P),np.hypot(p[1],p[2])
EPH=[curve(j) for j in range(111)]
def data(s):
    D=[]
    try: g=np.array(json.load(open('data/lc/%s.json'%s['gid']))['G'],float); D.append((g[0]+55197.,-2.5*np.log10(np.where(g[1]>0,g[1],np.nan))))
    except Exception: pass
    for o in ([] if '-gaia' in sys.argv else s['oid']):
        try: a=np.array([l.split(',')[:2] for l in open(f'data/ztf/{o}.csv').read().split('\n')[1:] if l],float); D.append((a[:,0],a[:,1]))
        except Exception: pass
    out=[]
    for i,(t,m) in enumerate(D):
        b=np.floor(t/30.); 
        for u in np.unique(b): q=b==u; out.append((np.median(t[q]),np.nanmedian(m[q]),i))
    return np.array([x for x in out if x[0]>56860 and np.isfinite(x[1])])
def fit(d,P,tm):
    r=[]
    for lo,hi in((56860,58868),(58868,63000)):
        q=(d[:,0]>=lo)&(d[:,0]<hi); x=d[q]
        if len(x)<10: r.append(None); continue
        a=2*np.pi*(x[:,0]-tm)/P; H=np.c_[(x[:,2][:,None]==np.unique(x[:,2])[None,:]).astype(float),-np.cos(a),-np.sin(a)]; p=np.linalg.lstsq(H,x[:,1],rcond=None)[0]; r.append((p[-2],p[-1]))
    return r
if __name__=='__main__':
    S=json.load(open('data/targets.json')); rng=np.random.default_rng(5); W=(.75,.45)   # fixed weights of the two segments, about the mean coherence
    import csv; E1={int(e['n']):e for e in csv.DictReader(open('data/ephem.csv'))}; dp=[]
    for j in range(111): e=E1[j+1]; mid=(float(e['t0'])+float(e['t1']))/2; x=(mid-EPH[j][1])/EPH[j][0]-(mid-float(e['tmax_d']))/float(e['P_drawn']); dp.append((x+.5)%1-.5)
    dp=np.array(dp); print('two readings of the red curves: phase difference median %.3f, robust sd %.3f, max %.3f cycle; period ratio sd %.4f; amplitude ratio median %.3f'%(np.median(dp),1.48*np.median(abs(dp-np.median(dp))),abs(dp).max(),np.std([EPH[j][0]/float(E1[j+1]['P_drawn']) for j in range(111)]),np.median([EPH[j][2]/float(E1[j+1]['A_d']) for j in range(111)])))
    for pre in [x for x in sys.argv[1:] if x[0]!='-']:
        L=[(j,data(S[('G15_%03d' if pre=='G' else 'Q%03d')%(j+1)])) for j in range(111) if (('G15_%03d' if pre=='G' else 'Q%03d')%(j+1)) in S]; L=[(j,d) for j,d in L if len(d)>(10 if '-gaia' in sys.argv else 20)]
        def F(eph,shift=None):
            n=q=0
            for i,(j,d) in enumerate(L):
                P,tm,A=eph[i]; r=fit(d,P,tm+(0 if shift is None else shift[i]*P))
                for w,x in zip(W,r):
                    if x: n+=w*np.clip(x[0]/A,-3,3); q+=w*w
            return n/q
        base=[EPH[j] for j,_ in L]; f=F(base); N=np.array([F(base,rng.uniform(0,1,len(L))) for _ in range(300)]); Sw=np.array([F([base[i] for i in rng.permutation(len(L))]) for _ in range(300)])
        print('SECOND PROGRAM',pre,'objects',len(L),'share F = %.3f; random phases: mean %.3f width %.3f; swapped ephemerides: mean %.3f width %.3f; p (random phases) %.3f'%(f,N.mean(),N.std(),Sw.mean(),Sw.std(),(N>=f).mean()))
