import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import io,contextlib
from c2 import *
from scipy.stats import spearmanr,norm
N=[t['name'] for t in T21 if not t['bad'] and np.isfinite(t['pi']) and S3.get(t['name']) and S4.get(t['name'])]
B,Z=-3.299,-.217
def F4(n=N,dp=0.,ds=1.,**k):
    r=fit(n,4,B,Z,dp,ds,**k); s=max(1,math.sqrt(r['chi2']/(r['n']-2))); return r,s
def scatter():
    print('== scatter of the DR4 Cepheids (shift and luminosity free, so nothing sealed is shown)')
    r,s=F4(); S=r['S']; z=r['z']; g=col(S,'gof'); r3=fit(N,3,B,Z); p4,p3=corr4(S)-off(),corr3([S3[n] for n in N]); e4,e3=1.1*col(S,'parallax_error'),1.1*col([S3[n] for n in N],'parallax_error')
    print(f"chi2 DR4 {r['chi2']:.0f} DR3 {r3['chi2']:.0f} for {r['n']-2}; mean error DR4 {1000*e4.mean():.1f} DR3 {1000*e3.mean():.1f} uas"); lat=col([S3[n] for n in N],'ecl_lat')
    x=dict(gof=g,G=col(S,'gmag'),colour=col(S,'bp_rp'),logP=np.array([t['logP'] for t in T21 if t['name'] in N]),parallax=p4,abs_ecl_lat=np.abs(lat),FeH=np.array([t['fe'] for t in T21 if t['name'] in N]))
    for k,v in x.items(): a,b=spearmanr(v,z),spearmanr(v,np.abs(z)); print(f'  {k:12s} with residual: rho {a[0]:+.2f} (p {a[1]:.2f});  with |residual|: rho {b[0]:+.2f} (p {b[1]:.3f})')
    o=np.argsort(-np.abs(z))[:8]; print('  largest:',[(r['names'][i],round(z[i],1),'gof %.0f'%g[i],'DR3 residual %.1f'%r3['z'][i]) for i in o]); print(f'  skewness of residuals {np.mean((z-z.mean())**3)/z.std()**3:+.2f}; residuals DR4 against DR3: rho {spearmanr(z,r3["z"])[0]:+.2f}')
    d=1000*(p4-p3); print(f'  DR4 - DR3 corrected parallax: scatter {d.std():.0f} uas, median {np.median(d):+.1f}, against combined error {1000*np.hypot(e4,e3).mean():.0f}')
    q=lambda ks,l,**k:print(f"  {l:44s} n {len(ks):2d} change of M {1000*(F4(ks,**k)[0]['M']-r['M']):+.0f} mmag (error {1000*F4(ks,**k)[0]['sM']:.0f}), change of shift {F4(ks,**k)[0]['d']-r['d']:+.1f}, chi2/dof {F4(ks,**k)[0]['chi2']/(len(ks)-2):.2f}")
    G=dict(zip(r['names'],g)); med=np.median(g); q([n for n in N if G[n]<=med],'half with the lower gof'); q([n for n in N if G[n]>med],'half with the higher gof'); q([n for n in N if G[n]<5],'gof < 5'); A=dict(zip(r['names'],np.abs(z))); q([n for n in N if A[n]<2.5],'without residuals above 2.5 sigma'); q(N,'errors doubled',infl=2.); q(N,'intrinsic scatter 0.10 mag',sint=.10)
    q([n for n in N if dict(zip(r['names'],x['G']))[n]<np.median(x['G'])],'brighter half'); return
def quasars():
    f=D+'g/qso_bins.csv'
    if not os.path.exists(f): print('quasars not in yet'); return
    print('== corrected parallax of quasars (G<19, gof<4) by |b|:',' | '.join(f"{5*int(F(r['k']))}-{5*int(F(r['k']))+5}: {1000*F(r['swp'])/F(r['sw']):+.1f}+-{1050*F(r['sw'])**-.5:.1f}" for r in sorted(rows('qso_bins.csv'),key=lambda r:F(r['k']))[:18]))
    R=rows('qso_lowb.csv'); p=1000*(col(R,'parallax')-col(R,'z')); e=1050*col(R,'parallax_error'); b,g,gof=np.abs(col(R,'b')),col(R,'gmag'),col(R,'gof')
    for lo,hi in ((0,5),(5,8),(8,11),(11,15)):
        for g0,g1 in ((0,18),(18,19),(19,20)):
            k=(b>=lo)&(b<hi)&(g>=g0)&(g<g1)&(gof<4)&np.isfinite(p)&(np.abs(p)<5*np.hypot(e,30)); w=e[k]**-2; print(f'  |b| {lo}-{hi} G {g0}-{g1}: n {k.sum():6d} mean {np.average(p[k],weights=w):+.1f} +- {w.sum()**-.5:.1f}',end=';'); 
        print()
def main():
    import a2,b2
    with contextlib.redirect_stdout(io.StringIO()):
        r=b2.run(4); q=b2.run(4,wt=b2.cephw); L=a2.build(4); d,C,zc,dep=a2.vec(L,4); m,e=a2.est(d,C+zc,'',False)
    gi,gw=r[0],q[0]; print(f'== giants {gi[0]:+.1f} +- {gi[1]:.1f}; weighted like Cepheids {gw[0]:+.1f} +- {gw[1]:.1f}; Cepheids against clusters {m:+.1f} +- {e:.1f}')
    ref=fit(N,3,B,Z,ds=.01); nomw=H0(drop=H0()[4]+H0()[5]); out={}
    print(f"DR3 reference (prior 0 +- 10): M {ref['M']:.3f} +- {ref['sM']:.3f} shift {ref['d']:+.1f} +- {ref['sd']:.1f}; ladder without the Milky Way: M {nomw[2]:.3f} +- {nomw[3]:.3f} H0 {nomw[0]:.2f} +- {nomw[1]:.2f}")
    for lab,dp,ds in (('(i) giants, 5 uas',gi[0],math.hypot(gi[1],5)),('(i) giants, 3 uas',gi[0],math.hypot(gi[1],3)),('(i) giants weighted, 5 uas',gw[0],math.hypot(gw[1],5)),('(ii) own clusters, 5 uas',m,math.hypot(e,5)),('(iii) 0 +- 10',0,10),('no prior',0,1000),('fixed 0',0,.01),('fixed +14 (pulsator paper)',14,.01),('fixed +27 (Ding, good binaries)',26.67,.01),('fixed +34 (Ding, good, G < 8)',34.32,.01),('fixed +45 (Ding, all binaries)',45.05,.01),('DR3 as reference',None,None)):
        if dp is None: f,s=ref,1.
        else: f,s=F4(dp=dp/1000,ds=ds/1000)
        dM=f['M']-ref['M']; M=-5.9034+dM; sM=math.hypot(f['sM']*s,.010); a=H0(M,sM); b=H0(M,sM,drop=(3213,3214)); out[lab]=a
        print(f"{lab:28s} M {f['M']:.3f} +- {f['sM']*s:.3f} (scale {s:.2f}) shift {f['d']:+5.1f} +- {f['sd']*s:.1f} | H0 {a[0]:.2f} +- {a[1]:.2f} | Milky Way alone {b[0]:.2f} +- {b[1]:.2f} | chi2 {f['chi2']:.1f} | M minus M of LMC + NGC 4258 {M-nomw[2]:+.3f} +- {math.hypot(sM,nomw[3]):.3f}")
    sh=fit(N,4,B,Z,M0=nomw[2]-(-5.9034-ref['M']),sM0=nomw[3]); s=math.sqrt(max(1,(sh['chi2'])/(sh['n']-1))); print(f"shift demanded by the LMC + NGC 4258 luminosity (put on the 2021 scale): {sh['d']:+.1f} +- {sh['sd']*s:.1f}; without that change of scale:",end=' '); sh=fit(N,4,B,Z,M0=nomw[2],sM0=nomw[3]); print(f"{sh['d']:+.1f} +- {sh['sd']*s:.1f}")
    a=out['(i) giants, 5 uas']; print('sigma above Planck 67.4 +- 0.5: published 73.04+-1.04:',round((73.04-67.4)/math.hypot(1.04,.5),2),'; here with 0.3 extra:',round((a[0]-67.4)/math.sqrt(a[1]**2+.09+.25),2)); base=H0(); print('dH0 per 0.01 mag in the Gaia row:',round(H0(-5.9134,.025)[0]-base[0],3))
if __name__=='__main__':
    scatter(); quasars()
    if OPEN: main()
    else: print('sealed: no mean and no H0 printed')
