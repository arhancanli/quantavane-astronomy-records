# (a) Cepheids against their own clusters. usage: a2.py [esa]
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib2 import *
from scipy.optimize import minimize
T=[r for r in tsv('cra_table2-4.tsv')]; T10={nm(r['Cepheid']):r for r in tsv('cra_table10.tsv')}
ids={r['name']:r['id4'] for r in csv.DictReader(open(D+'cc_ids.csv'))}
from c2 import C4,C3
HST={'CF CAS','CG CAS','CS VEL','CV MON','RS ORI','TW NOR','V CEN','V340 NOR','V367 SCT','X VUL','DL CAS','U SGR','XZ CAR','S NOR','WX PUP','SV VUL','X PUP'}
def cluster(t,dr):
    f=f"cl{dr}_{re.sub(chr(92)+'W','_',t['Cluster'])}.csv"
    if not os.path.exists(D+'g/'+f): return None
    R=rows(f); g=col(R,'gmag'); gof=col(R,'gof')
    ok=(g>13.5)&(g<17.5)&(gof<5)&np.isfinite(col(R,'parallax'))
    if dr==4: ok&=np.array([r['unrel']=='false' and r['astrometry_origin']=='all_source_astrometry' for r in R])
    R=[r for r,o in zip(R,ok) if o]; p=corr4(R) if dr==4 else corr3(R); k=np.isfinite(p); R=[r for r,o in zip(R,k) if o]; p=p[k]
    e=1.1*col(R,'parallax_error'); x,y=col(R,'pmra')-float(t['pmRACl']),col(R,'pmdec')-float(t['pmDECl']); ex,ey=1.1*col(R,'pmra_error'),1.1*col(R,'pmdec_error'); p0=float(t['plxCl'])/1000
    depth=.010*p0**2; out=np.hypot(x,y)>.6; po=np.where(out)[0]
    if len(po)>1500: po=po[::len(po)//1500+1]
    kd=np.zeros(len(p))
    bw=np.hypot(e,.04)
    for j in po: kd+=np.exp(-.5*((p-p[j])/bw)**2)/bw/2.5066
    kd=(kd+1e-3)/len(po); s2p=e**2+depth**2
    def nll(q):
        cx,cy,ls,m,lf=q; s=np.exp(ls); fr=1/(1+np.exp(-lf)); vx,vy=ex**2+s*s,ey**2+s*s
        cl=np.exp(-.5*((x-cx)**2/vx+(y-cy)**2/vy+(p-m)**2/s2p))/np.sqrt(vx*vy*s2p)/15.7496
        return -np.sum(np.log(fr*cl+(1-fr)*kd/4+1e-300))
    best=None
    for ls in (-2.5,-1.8):
        for m0 in (p0,np.median(p[np.hypot(x,y)<.2]) if (np.hypot(x,y)<.2).sum()>5 else p0):
            r=minimize(nll,[0,0,ls,m0,-1.],method='Nelder-Mead',options=dict(maxiter=4000,maxfev=4000,xatol=1e-5,fatol=1e-4,initial_simplex=np.array([[0,0,ls,m0,-1.]]+[[.05,0,ls,m0,-1.],[0,.05,ls,m0,-1.],[0,0,ls+.4,m0,-1.],[0,0,ls,m0+.02,-1.],[0,0,ls,m0,0.]])))
            if best is None or r.fun<best.fun: best=r
    q=best.x; h=np.array([.002,.002,.05,.002,.1]); Hs=np.zeros((5,5))
    for i in range(5):
        for j in range(5):
            a=np.eye(5)[i]*h; b=np.eye(5)[j]*h; Hs[i,j]=(nll(q+a+b)-nll(q+a-b)-nll(q-a+b)+nll(q-a-b))/(4*h[i]*h[j])
    try: em=np.sqrt(np.linalg.inv(Hs)[3,3])
    except Exception: em=np.nan
    cx,cy,ls,m,lf=q; s=np.exp(ls); fr=1/(1+np.exp(-lf)); vx,vy=ex**2+s*s,ey**2+s*s
    cl=fr*np.exp(-.5*((x-cx)**2/vx+(y-cy)**2/vy+(p-m)**2/s2p))/np.sqrt(vx*vy*s2p)/15.7496; pm=cl/(cl+(1-fr)*kd/4)
    w=pm/s2p; w/=w.sum(); sel=np.argsort(-w)[:60]; w2=w[sel]/w[sel].sum()
    return dict(m=m,e=em,n=pm.sum(),s=s,mem=[R[i] for i in sel],w=w2,off=np.hypot(cx,cy))
# change 1 of RULE2.md
def accept(t,c):
    d=1000*c['m']-F(t['plxCl']); return bool(c['off']<=.25 and 1/3<=c['n']/F(t['Nmemb'])<=3 and np.isfinite(c['e']) and abs(d)<=3*math.sqrt(1e6*c['e']**2+F(t['e_plxCl'])**2+100))
PMIN=.10
def star(t,dr):
    n=nm(t['Cepheid']); vc=rows('vcep.csv')
    if n in('CE CAS A','CE CAS B'):
        a,d=359.53880,61.21368; k=sorted(vc,key=lambda r:math.hypot((F(r['ra'])-a)*.48,F(r['dec'])-d))[:2]; k.sort(key=lambda r:F(r['gmag'])); i=k[0 if n[-1]=='A' else 1]['source_id']; 
        if math.hypot((F(k[1]['ra'])-a)*.48,F(k[1]['dec'])-d)>.002: return None
    elif n.startswith('ATO'):
        a,d=297.7863,25.3136; k=min(vc,key=lambda r:math.hypot((F(r['ra'])-a)*.9,F(r['dec'])-d)); i=k['source_id']
        if math.hypot((F(k['ra'])-a)*.9,F(k['dec'])-d)>.002: return None
    else: i=ids.get(n)
    if dr==4:
        r=C4.get(i)
        if r is None:   # not in the first list: gaia_source line of the cone, only if ordinary solution
            for f in glob.glob(D+'g/cl4_*.csv'):
                for q in csv.DictReader(open(f)):
                    if q['source_id']==i and q['astrometry_origin']=='all_source_astrometry': return dict(q,astro_pipeline='3')
        return r
    r=C3.get(i)
    if r is None:
        for f in glob.glob(D+'g/cl3_*.csv'):
            for q in csv.DictReader(open(f)):
                if abs(F(q['ra'])-F(k['ra'] if isinstance(k,dict) else k[0 if n[-1]=='A' else 1]['ra']))<2e-4 and F(q['gmag'])<13 and abs(F(q['dec'])-F((k if isinstance(k,dict) else k[0 if n[-1]=='A' else 1])['dec']))<1e-4: return q
    return r
def build(dr,gold=True,full=False,say=True):
    import pickle; f=D+f'cl_fit{dr}.pkl'; CL=pickle.load(open(f,'rb')) if os.path.exists(f) else {}
    L=[]
    for t in T:
        if int(t['recno'])>34 and gold: continue
        if t['Cepheid'].startswith('ATO') or (not full and F(t['Pmemb'])<PMIN): continue
        if t['Cluster'] not in CL:
            c=cluster(t,dr)
            if c is None: continue
            CL[t['Cluster']]=c
        if not accept(t,CL[t['Cluster']]):
            if say: print(f"cluster not accepted DR{dr}",t['Cluster'],t['Cepheid'],'offset %.2f mas/yr members %.0f of %s parallax %.0f published %s'%(CL[t['Cluster']]['off'],CL[t['Cluster']]['n'],t['Nmemb'],1000*CL[t['Cluster']]['m'],t['plxCl']))
            continue
        s=star(t,dr)
        if s is None or not np.isfinite(F(s['parallax'])): print('no ordinary solution',t['Cepheid'],dr); continue
        if dr==4 and (s['unrel']!='false' or s['astro_pipeline']!='3'): print('unreliable',t['Cepheid']); continue
        L.append((t,s,CL[t['Cluster']]))
    pickle.dump(CL,open(f,'wb')); return L
def vec(L,dr,esa=True):
    S=[s for t,s,c in L]; p=corr4(S) if dr==4 else corr3(S); e=1.1*col(S,'parallax_error'); n=len(L)
    d=p-np.array([c['m'] for t,s,c in L]); C=np.zeros((n,n)); a,b=col(S,'ra'),col(S,'dec'); dep=[]
    for i,(t,s,c) in enumerate(L):
        dep.append(.001*c['m']**2*max(5.,F(t['Sep'])))
        for j,(t2,s2,c2) in enumerate(L):
            mi,mj=c['mem'],c2['mem']; ai,di,aj,dj=col(mi,'ra'),col(mi,'dec'),col(mj,'ra'),col(mj,'dec')
            C[i,j]=V(a[i],b[i],a[j],b[j],dr)-V(a[i],b[i],aj,dj,dr)@c2['w']-V(a[j],b[j],ai,di,dr)@c['w']+c['w']@pairV(ai,di,aj,dj,dr)@c2['w']
            if t['Cluster']==t2['Cluster']: C[i,j]+=c['e']**2
        C[i,i]+=e[i]**2+dep[-1]**2
    zc=np.zeros((n,n))
    if dr==4 and esa:
        A=S+[m for t,s,c in L for m in c['mem']]; W=np.zeros((len(A),n)); k=n
        for i,(t,s,c) in enumerate(L): W[i,i]=1; W[k:k+len(c['mem']),i]=-c['w']; k+=len(c['mem'])
        z,ez,zc=calcZ(col(A,'gmag'),cc4(A),col(A,'ra'),col(A,'dec'),W=W,nargout=3); global ZERR; ZERR=np.nanmax(np.abs(z-col(A,'z')))
    return d,C,zc,np.array(dep)
def est(d,C,lab,blind):
    m,e,x,w=gls(d,C); k=max(1,math.sqrt(x/max(1,len(d)-1))); rng=np.random.default_rng(5); b=[np.median(rng.choice(d,len(d))) for _ in range(2000)]
    print(f'{lab:46s} n {len(d):2d} '+('mean hidden' if blind else f'mean {1000*m:+6.1f}')+f' +- {1000*e*k:4.1f} (chi2 {x:.1f}, scale {k:.2f}) '+('median hidden' if blind else f'median {1000*np.median(d):+6.1f}')+f' +- {1000*np.std(b):.1f}  scatter {1000*np.std(d,ddof=1):.0f}'); return 1000*m,1000*e*k
def mix(L,d,C,blind,lab):   # every star, outlier with prior probability 1 - Pmemb and width 150 uas
    P=np.clip([F(t['Pmemb']) for t,s,c in L],.005,.995); v=np.diag(C)
    def nll(q,k=None):
        k=np.arange(len(d)) if k is None else k; m,ls=q; w=v[k]*(1+np.exp(2*np.clip(ls,-8,3))); r=(d[k]-m)**2
        return -np.sum(np.log(P[k]*np.exp(-.5*r/w)/np.sqrt(w)+(1-P[k])*np.exp(-.5*r/(w+.15**2))/np.sqrt(w+.15**2)+1e-300))
    f=lambda k: min((minimize(nll,[a,-1.],args=(k,),method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-6)) for a in np.percentile(d,(30,50,70))),key=lambda r:r.fun).x
    a=np.arange(len(d)); m=f(a)[0]; J=np.array([f(np.delete(a,i))[0] for i in a]); e=math.sqrt((len(d)-1)/len(d)*np.sum((J-J.mean())**2))
    print(f'{lab:46s} n {len(d):2d} '+('mean hidden' if blind else f'mean {1000*m:+6.1f}')+f' +- {1000*e:4.1f} (jackknife)')
def report(L,dr,tag):
    d,C,zc,dep=vec(L,dr); bl=dr==4 and not OPEN; print(f'--- DR{dr} {tag}: {len(L)} Cepheids in {len({t["Cluster"] for t,s,c in L})} clusters')
    if dr==3:
        q={t['Cluster']:(1000*c['m']-F(t['plxCl']),c['e']*1000,c['n'],F(t['Nmemb'])) for t,s,c in L}; v=np.array([x[0] for x in q.values()]); print(f'{tag} cluster parallax mine - published: mean {v.mean():+.1f} median {np.median(v):+.1f} scatter {v.std(ddof=1):.1f} uas; worst',sorted(((round(x[0]),k,round(x[2])) for k,x in q.items()),key=lambda z:-abs(z[0]))[:4])
        pub=np.array([F(t['plxCep'])-F(t['plxCl']) for t,s,c in L]); pe=np.array([math.hypot(F(t['e_plxCep']),F(t['e_plxCl'])) for t,s,c in L]); print(f'{tag} published table, same stars: {np.average(pub,weights=pe**-2):+.1f} +- {np.sum(pe**-2)**-.5:.1f}; my Cepheid parallaxes - table: {np.mean(1000*corr3([s for t,s,c in L])-np.array([F(t["plxCep"]) for t,s,c in L])):+.1f}')
    else: print(f'my Z against the archive value: max difference {1000*ZERR:.3f} uas; formal error of mean Z difference {1000*math.sqrt(np.ones(len(d))@zc@np.ones(len(d)))/len(d):.2f} uas')
    C=C+zc; g=col([s for t,s,c in L],'gof'); P=np.array([F(t['Pmemb']) for t,s,c in L]); Se=np.array([F(t['Sep']) for t,s,c in L]); h=np.array([nm(t['Cepheid']) in HST for t,s,c in L])
    est(d,C,f'{tag} MEAN',bl); sub=lambda k: (d[k],C[np.ix_(k,k)])
    for lab,k in (('without the 5 highest gof',g<np.sort(g)[-5]),('separation < 10 pc and probability > 0.1',(Se<10)&(P>.1)),('HST stars only',h),('stars not in the HST list',~h),('flat independent errors',None)):
        if k is None: est(d,np.diag(np.diag(C)),lab,bl)
        else: k=np.where(k)[0]; est(*sub(k),lab,bl)
    if tag=='FULL': mix(L,d,C,bl,'outlier mixture, prior 1 - Pmemb')
    with open(D+f'a_dr{dr}{"_full" if tag=="FULL" else ""}.csv','w') as fo:
        fo.write('cepheid,cluster,gof,G,cl_plx_uas,cl_err,members,err_total,residual_minus_mean_over_err,Pmemb\n'); m,_,_,_=gls(d,C)
        for i,(t,s,c) in enumerate(L): fo.write(f"{t['Cepheid']},{t['Cluster']},{g[i]:.1f},{F(s['gmag']):.2f},{1000*c['m']:.1f},{1000*c['e']:.1f},{c['n']:.0f},{1000*C[i,i]**.5:.1f},{(d[i]-m)/C[i,i]**.5:+.2f},{t['Pmemb']}\n")
if __name__=='__main__':
    for dr in (3,4):
        report(build(dr),dr,'PRIMARY'); report(build(dr,full=True,say=False),dr,'FULL')
