"""After unblinding: route D (registered in N10c); a second, plain-median program for Test 1; H0 numbers; Test 3 without known binaries."""
import sys,csv,glob,json,numpy as np
from collections import defaultdict
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
# ---- independent plain program: no weights, no likelihood, nothing imported from cluster_zp
kind={r['dr3_id']:(r['cluster'],r['kind']) for r in csv.DictReader(open(D+'cluster_stars.csv'))}; f=defaultdict(list); br=[]; seen=set()
for fn in glob.glob(D+'gaia/cl_dr4_*.csv'):
    for r in csv.DictReader(open(fn)):
        if r['sid'] in seen or r['astrometry_origin']!='all_source_astrometry' or r['unreliable_astrometry']!='false' or not r['tentative_parallax_bias'] or not r['bp_rp']: continue
        if float(r['astrometric_gof_al'])>=5: continue
        seen.add(r['sid']); c,k=kind[r['sid']]; v=1000*(float(r['parallax'])-float(r['tentative_parallax_bias'])); u=1000*float(r['parallax']); g=float(r['phot_g_mean_mag'])
        if k=='f' and 13.5<=g<17: f[c].append((v,u))
        elif k=='b': br.append((c,v,u,g,float(r['bp_rp'])))
med={c:np.median(np.array(x),0) for c,x in f.items() if len(x)>=15}
def m(sel):
    d=np.array([b[1]-med[b[0]][0] for b in br if b[0] in med and sel(b)]);u=np.array([b[2]-med[b[0]][1] for b in br if b[0] in med and sel(b)]); return 'corrected median %+.1f +- %.1f, uncorrected %+.1f, n %d'%(np.median(d),1.253*1.4826*np.median(abs(d-np.median(d)))/len(d)**.5,np.median(u),len(d))
box=lambda b:6<=b[3]<10.8 and 1<=b[4]<=2.2
print('PLAIN medians, primary box:',m(box)); print('  G<9:',m(lambda b:box(b) and b[3]<9)); print('  near clusters plx>0.7:',m(lambda b:box(b) and med[b[0]][0]>700)); print('  far clusters plx<0.45:',m(lambda b:box(b) and med[b[0]][0]<450))
import h0,ceph_fit as cf,ceph_vs_cluster as cc
o=cc.run('dr4',False)['all']; b,Z=h0.b,h0.Z; n3,a3,_=h0.arrays('dr3'); n4,a4,_=h0.arrays('dr4'); base=cf.fit(b=b,Z=Z,**a3)
def row(q): 
    sc=max(1,(q[4]/(len(q[5])-2))**.5); return -5.9034+q[0]-base[0],np.hypot(q[1]*sc,.01),sc
qD=cf.fit(b=b,Z=Z,d0=o[0],sd0=np.hypot(o[1],3),**a4); r,s,_=row(qD); h=h0.H(r,s); hm=h0.H(r,s,True); print('ROUTE D: M %.3f shift %+.1f +- %.1f chi2 %.1f | H0 all %.2f +- %.2f  MW only %.2f +- %.2f'%(qD[0],qD[2],qD[3],qD[4],*h[:2],*hm[:2]))
q0=cf.fit(b=b,Z=Z,free=False,d0=0.,**a4); q14=cf.fit(b=b,Z=Z,free=False,d0=14.,**a4)
for t,q in (('shift fixed 0',q0),('shift fixed 14',q14)):
    r,s,sc=row(q); hm=h0.H(r,s,True); h=h0.H(r,s); print('%s: M %.3f chi2 %.1f (error scale %.2f) H0 all %.2f, MW only %.2f'%(t,q[0],q[4],sc,h[0],hm[0]))
res=json.load(open(D+'h0_result.json')); B=res['B: shift from clusters (PRIMARY)']; A3=res['DR3 route A (public)']; print('H0(DR4)-H0(DR3): all %+.2f, MW only %+.2f; tension with 67.4+-0.5 using +-%.2f: %.1f sigma'%(B[4]-A3[4],B[6]-A3[6],np.hypot(B[5],.3),(B[4]-67.4)/np.hypot(np.hypot(B[5],.3),.5)))
