import sys,io; sys.path.insert(0,'.'); sys.path.insert(0,'PATH_TO_TAP_HELPER')
from c3_lib import *; from tapr import q
from scipy.stats import multivariate_t as MT
src=open('c3_six.py').read(); a=src.index('MA=['); b=src.index('for n in N:'); exec(src[a:b])
vis,el,R,T=load(); o=json.load(open('refit.json')); rows=list(csv.DictReader(open('mass_265.csv'))); K={r['source_id']:r for r in csv.DictReader(open('k1a0_265.csv'))}
S=[r for r in R if r['apogee_id'] in('2M12534519+4232133','2M00420530+0015325')]
g={x['source_id']:x for x in csv.DictReader(io.StringIO(q(f"select b.source_id,g.phot_g_mean_mag as g,g.bp_rp,g.ruwe,t.ks_m,t.h_m from gaiadr3.gaia_source as g join gaiadr3.tmass_psc_xsc_best_neighbour as b on b.source_id=g.source_id join gaiadr1.tmass_original_valid as t on t.designation=b.original_ext_source_id where g.source_id in ({','.join(r['gaia_dr4'] for r in S)})",9,3,90)))}
for r in S:
    s0=r['gaia_dr4']; t=T[(r['set'],s0)]; v,jd,e,V=good(vis,t['ap']); s=Star(el[(s0,t['st'])],jd,V,e); rng=np.random.default_rng(1); sg=min((1,-1),key=lambda z:s.fixed(z,s.starts(z,rng)[0])[0]); Z,w,es,_=samp(s,sg,0,rng); Zf,wf,ef,_=samp(s,sg,1,rng); f=wf@Zf[:,-1]; sf=math.sqrt(wf@(Zf[:,-1]-f)**2); X=s.mu+Z@s.L.T
    k=g.get(s0,{}); mk=F(k.get('ks_m'))+5*math.log10(s.mu[1]/100); M0=mann(mk); x=o[r['set']+s0]
    for lab,m in (('Mann',M0),('Gaia',t['M1'])): print(r['apogee_id'],lab,'M1 %.3f'%m,'mass %.0f (%.0f-%.0f)'%tuple(wq(dark(X,np.maximum(rng.normal(m,.1*m,len(X)),.03)),w,[.5,.023,.977])))
    print('   f %.2f+-%.2f'%(f,sf),'chi2 dark %.1f still %.1f'%(x['c1'],x['c0']),'n%d ep%d'%(x['n'],x['ep']),'P %.0f sig %.0f'%(t['P'],t['sig']),t['st'],'G',k.get('g','')[:5],'MKs %.2f'%mk,'plx %.1f'%s.mu[1],'ruwe',k.get('ruwe','')[:4],'| Gaia rows',[(m['combination_method'],m['m1'][:5],m['m2_lower'][:6],m['m2_upper'][:6],'lowmass p '+m['lowmass_candidate_hrd_proba'][:5]) for m in rows if m['source_id']==s0],'k1a0',{a:b[:8] for a,b in K.get(s0,{}).items() if a in('gaia_candidate_id','p_dark','m2_dark','c_bright','strict_sample')})
    md=rv(np.array([w@X]),jd)[0]*sg; md-=((md-V)@s.w)/s.w.sum(); c=np.cumsum(np.r_[1,np.diff(jd)>15]); print('   epochs',' | '.join('%d %.2f+-%.2f (%.2f)'%(jd[c==z].mean()-2450000,np.average(V[c==z],weights=1/e[c==z]**2),(1/e[c==z]**2).sum()**-.5,md[c==z].mean()) for z in range(1,c.max()+1)))
    # swap
    k=N=0; own=min(s.starts(z,rng,3000)[1] for z in(1,-1)); good_=0; src2=open('c3_swap.py').read(); 
    ns={}; exec(src2[src2.index('FG='):src2.index('vis,el,R,T=load()')],globals())
    for u0 in R[::2]:
        if u0['gaia_dr4']==s0: continue
        u=T[(u0['set'],u0['gaia_dr4'])]; mu,L=prior(el[(u['sid'],u['st'])])
        for j in range(2):
            Y=mu+rng.normal(size=(2500,L.shape[1]))@L.T; Y=Y[(Y[:,0]>0)&(Y[:,1]>0)&(Y[:,3]<.985)&(Y[:,3]>=0)&(Y[:,5]>.3*mu[5])]
            if len(Y)<100: break
            if j: Y[:,6]+=rng.uniform(0,mu[5])
            m=rv(Y,jd); m0=m-(m@s.w)[:,None]/s.w.sum()
            if math.sqrt(np.median((m0**2)@s.w))<3: continue
            N+=1; k+=line(m.astype(np.float32),V,e)
    print('   swap',k,'of',N)
print('RESULT miss')
