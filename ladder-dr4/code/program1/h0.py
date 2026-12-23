"""Test 2: Milky Way Cepheid calibration and H0 with DR3 and DR4. usage: h0.py [unblind]"""
import csv,json,sys,os,numpy as np
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import cluster_zp as cz, ceph_fit as cf, ladder
D=cz.D; UB='unblind' in sys.argv; bl=json.load(open(D+'.blind.json')); bM=0. if UB else bl['M']; bd=0. if UB else bl['delta_uas']
ID={r['name']:r['dr3_id'] for r in csv.DictReader(open(D+'ceph_ids.csv'))}
ASA={r['source_id']:r for r in csv.DictReader(open(D+'ceph_asa.csv'))}; XP=('5620098679741674496',8.089882,-0.06474533478269211)
SRC='asa'
def raw(rel):
    """Cepheids: no quality cut here (stars fixed by Riess 2021), keep flags"""
    import glob; o={}
    A=cz.load(rel,'gaia/ce')
    for r in csv.DictReader(open(D+f'gaia/ce_{rel}_000.csv')): 
        if r['sid'] in A: o[r['sid']]=(A[r['sid']],r)
    if rel=='dr4' and SRC=='asa':
        rows=[(r['sid'],r['source_id'],r['tentative_parallax_bias'],r['phot_g_mean_mag'],r['bp_rp'],r['astrometry_origin']) for r in csv.DictReader(open(D+'gaia/ce_dr4_000.csv'))]
        rows.append((ID['X-PUP'],XP[0],XP[2],XP[1],'nan','all_source_astrometry')); o={}
        for sid,s4,z,g,c,org in rows:
            a=ASA[s4]; z=1e3*cz.F(z)
            if np.isfinite(z): o[sid]=((1e3*float(a['parallax'])-z,1.1e3*float(a['parallax_error']),float(g),cz.F(c),z,float(a['astrometric_gof_al'])<5 and org=='all_source_astrometry',0.),a)
    return o
R=[r for r in cf.r21() if '∗' not in r['flag']]
def arrays(rel,names=None,cut=False):
    A=raw(rel); L=[r for r in R if ID[r['name']] in A and np.isfinite(A[ID[r['name']]][0][0])]
    if names is not None: L=[r for r in L if r['name'] in names]
    if cut: L=[r for r in L if A[ID[r['name']]][0][5]]
    f=lambda k:np.array([float(r[k]) for r in L]); S=np.array([A[ID[r['name']]][0][:5] for r in L])
    return [r['name'] for r in L],dict(pi=S[:,0],spi=S[:,1],m=f('mW'),sm=f('smW'),logP=f('logP'),feh=f('FeH')),S
b,Z=-3.299,-.217
def H(row,sig,mw=False,cache={}):
    if not cache: cache['m']=ladder.load()
    y,L,C=cache['m']; y=y.copy(); C2=C.copy(); y[3208]=row; C2[3208,3208]=sig**2
    if mw: C2[3213,3213]=C2[3214,3214]=100.
    q,S,chi=ladder.solve(y,L,C2); h=10**(q[-1]/5); return h,h*np.log(10)/5*S[-1,-1]**.5,q[38]
if __name__=='__main__':
    n3,a3,S3=arrays('dr3'); tab=np.array([1e3*float(next(r for r in R if r['name']==n)['pi_edr3']) for n in n3])
    d=a3['pi']-tab; print('DR3 check: mine - published parallax: median %.1f, MAD %.1f, max |%.0f| uas, n %d; HST Cepheids G %.1f-%.1f median %.1f, BP-RP %.2f-%.2f median %.2f'%(np.median(d),np.median(abs(d-np.median(d))),abs(d).max(),len(d),S3[:,2].min(),S3[:,2].max(),np.median(S3[:,2]),np.nanmin(S3[:,3]),np.nanmax(S3[:,3]),np.nanmedian(S3[:,3])))
    base=cf.fit(b=b,Z=Z,**a3); print('DR3 route A: M %.3f +- %.3f shift %+.1f +- %.1f chi2 %.1f'%base[:5])
    n4,a4,S4=arrays('dr4'); print('DR4 stars',len(n4),'missing',set(n3)-set(n4),'fail quality:',[n for n,s in zip(n4,[raw('dr4')[ID[n]][0][5] for n in n4]) if not s])
    print('error ratio DR4/DR3 median %.2f, median DR4 error %.1f uas; DR4 bias Z median %.0f (DR3 %.0f)'%(np.median(a4['spi'])/np.median(a3['spi']),np.median(a4['spi'])/1.1,np.nanmedian(S4[:,4]),np.nanmedian(S3[:,4])))
    out={'DR3 route A':(base[0],base[1],base[2],base[3])}
    def show(t,o,base=base,sys_=.01,hide=False):
        sc=max(1.,(o[4]/max(1,len(o[5])-2))**.5); o=(o[0],o[1]*sc,o[2],o[3]*sc)+tuple(o[4:]); s=np.hypot(o[1],sys_); row=-5.9034+(o[0]-base[0]); h=H(row,s); hm=H(row,s,True); out[t]=(o[0],o[1],o[2],o[3],h[0],h[1],hm[0],hm[1])
        print('%-34s M %.3f +- %.3f  shift %+5.1f +- %.1f  chi2 %.1f/%d | H0 all %.2f +- %.2f  MW only %.2f +- %.2f'%(t,o[0]+bM,o[1],o[2] if (UB or 'public' in t) else float('nan'),o[3],o[4],len(o[5]),h[0]*10**(bM/5),h[1],hm[0]*10**(bM/5),hm[1]))
    bM0,bd0=bM,bd; bM=bd=0.; show('DR3 route A (public)',base,sys_=.0117); bM,bd=bM0,bd0
    print('---- DR4','UNBLINDED' if UB else 'BLINDED (M and shift carry hidden offsets)')
    oA=cf.fit(b=b,Z=Z,**a4); show('A: shift free, 10 uas prior',oA)
    n5,a5,_=arrays('dr4',cut=True); show('A, clean sample',cf.fit(b=b,Z=Z,**a5))
    SRC='gs'; n6,a6,_=arrays('dr4'); show('A, gaia_source parallaxes',cf.fit(b=b,Z=Z,**a6)); SRC='asa'
    r=oA[5]/oA[6]; print('largest pulls A',[(n4[i],round(float(r[i]),1)) for i in np.argsort(-abs(r))[:6]])
    f=D+'cluster_zp_dr4.json'
    if os.path.exists(f):
        t=json.load(open(f))['table'][0]; bo=bl['delta_uas'] if json.load(open(f))['blinded'] else 0.; de,se=t[1]-bo,np.hypot(t[2],3.)
        oB=cf.fit(b=b,Z=Z,d0=de,sd0=se,**a4); show('B: shift from clusters (PRIMARY)',oB)
        nq,aq,_=arrays('dr4',cut=True); show('B, quality cut',cf.fit(b=b,Z=Z,d0=de,sd0=se,**aq))
        for t2,bb,ZZ in (('B, slope -3.26, Z -.17',-3.26,-.17),('B, Z -.38 (C-MetaLL XI)',-3.299,-.38)):
            b3=cf.fit(b=bb,Z=ZZ,**a3); show(t2,cf.fit(b=bb,Z=ZZ,d0=de,sd0=se,**a4),base=b3)
        J=[]
        for k in range(len(n4)):
            q=np.arange(len(n4))!=k; J.append(cf.fit(b=b,Z=Z,d0=de,sd0=se,**{x:v[q] for x,v in a4.items()})[0])
        print('leave one out: M moves by at most %.3f (%s)'%(max(abs(np.array(J)-oB[0])),n4[int(np.argmax(abs(np.array(J)-oB[0])))]))
        r=oB[5]/oB[6]; print('largest pulls',[(n4[i],round(float(r[i]),1)) for i in np.argsort(-abs(r))[:5]])
    # route C
    import re; mem=list(csv.DictReader(open(D+'r22b_members.csv'))); idx={}
    for l in open(D+'hr_clusters.tsv'):
        v=l.split('\t')
        if len(v)>5: idx[re.sub(r'[^A-Za-z0-9]','',v[0]).lower()]=v[1].strip()
    CC=list(csv.DictReader(open(D+'ceph_r22b.csv')))
    for rel in ('dr3','dr4'):
        ast=cz.load(rel,'gaia/cm'); S={}
        for m in mem: S.setdefault(m['cluster'],[]).append((m['dr3_id'],'f'))
        Pm=cz.cluster_means(S,ast); L=[(r,Pm[idx[re.sub(r'[^A-Za-z0-9]','',r['cluster']).lower()]]) for r in CC if idx.get(re.sub(r'[^A-Za-z0-9]','',r['cluster']).lower()) in Pm]
        if len(L)<8: print('route C',rel,'only',len(L)); continue
        f=lambda k:np.array([float(r[k]) for r,_ in L]); a=dict(pi=np.array([p[0] for _,p in L]),spi=np.hypot([p[1] for _,p in L],7.),m=f('mW'),sm=f('smW'),logP=f('logP'),feh=f('FeH'))
        o=cf.fit(b=b,Z=Z,d0=0.,sd0=3.,**a)
        if rel=='dr3': c3=o; print('C DR3: M %.3f +- %.3f chi2 %.1f/%d (published, shift 0: -5.890 +- 0.018)'%(o[0],o[1],o[4],len(L)))
        else: show('C: cluster parallaxes, faint stars',o,base=(-5.9034,),hide=True)
    if UB:
        y,L,C=ladder.load(); C2=C.copy(); C2[3207,3207]=C2[3208,3208]=100.; q,S_,chi=ladder.solve(y,L,C2); m0,e0=q[38],S_[38,38]**.5; h=10**(q[-1]/5)
        out['LMC+N4258 only']=(m0,e0,0,0,h,h*np.log(10)/5*S_[-1,-1]**.5); print('ARBITER, no Milky Way: M %.3f +- %.3f  H0 %.2f +- %.2f'%(m0,e0,h,h*np.log(10)/5*S_[-1,-1]**.5))
        for t,o in out.items():
            if len(o)>6: mm=-5.9034+(o[0]-base[0]) if t[0]!='C' or 'route' in t else o[0]; print('   %-34s row %.3f  minus arbiter %+.3f = %+.1f sigma'%(t,mm,mm-m0,(mm-m0)/np.hypot(np.hypot(o[1],.01),e0)))
    if UB: json.dump(out,open(D+'h0_result.json','w'))
