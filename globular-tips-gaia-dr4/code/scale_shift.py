"""Gaia DR4 parallaxes of 31 globular clusters against published distances.  python code/scale_shift.py  -> logs/scale_shift.log, data/scale_shift.csv"""
from tips_lib import *
out=open(LOGS+'scale_shift.log','w'); T=[]
def say(*a): s=' '.join(map(str,a)); print(s); out.write(s+'\n')
say('clusters',len(ALL),'stars used',sum(int(r['n']) for r in rows('plx_dr4.csv')),'| with isochrone distance',len(G27),'| with a tip',len(G24))
S=[('27 clusters of the rule',G27,ISO),('26 without NGC 6366',[n for n in G27 if n!='6366'],ISO),('24 with a tip',G24,ISO),('31, mean distances BV21',ALL,BV)]
for z0,ez in((0,3),(2.5,2)):
    for t,ns,k in S: s,e,c=shift(ns,z0,ez,key=k); T.append((t,len(ns),z0,ez,round(s,4),round(e,4),round(c,1))); say(f'common offset {z0:+.1f} +- {ez}: {t:26s} s = {s:+.3f} +- {e:.3f} mag, chi2 {c:.1f}')
say('leave one out of the 27 (offset 0 +- 3): '+'; '.join('%s %+.3f (%.1f)'%(n,*[shift([m for m in G27 if m!=n])[i] for i in(0,2)]) for n in G27))
for t,ns,k in S: s,e,z,ze=free_offset(ns,key=k); say(f'offset left free: {t:26s} s = {s:+.3f} +- {e:.3f}, offset {z:+.1f} +- {ze:.1f} microarcsec')
D3=parallaxes('dr3')
for t,k,ns in(('isochrone',ISO,G27),('BV21',BV,ALL)): c=[n for n in ns if n in D3]; say(f'extra scatter from cluster to cluster, {t}: DR4 {extra_scatter(ns,k):.1f} microarcsec ({len(ns)}), DR3 {extra_scatter(c,k,D3):.1f} ({len(c)})')
d=np.array([D3[n][0]-1e3*float(C[n]['plx3']) for n in D3]); say('DR3 control, own minus Vasiliev and Baumgardt 2021: %d clusters, median %.1f, robust scatter %.1f'%(len(d),np.median(d),1.4826*np.median(abs(d-np.median(d)))))
dm={n:5*math.log10(float(C[n]['d_bv'])/float(C[n]['d_g'])) for n in G24}; w=np.array([1/((float(C[n]['ed_bv'])/float(C[n]['d_bv']))**2+(float(C[n]['ed_g'])/float(C[n]['d_g']))**2) for n in G24]); m=float((np.array(list(dm.values()))*w).sum()/w.sum()); say(f'BV21 minus isochrone modulus, 24 clusters: {m:+.4f} mag; s of the tip clusters through BV21 with offset +2.5 +- 2: {m+shift(ALL,2.5,2,key=BV)[0]:+.3f} +- {math.hypot(shift(ALL,2.5,2,key=BV)[1],2.17*w.sum()**-.5):.3f}')
say('error of s for the 24 clusters if the offset were known to 2, 1, 0 microarcsec: %.3f %.3f %.3f'%tuple(shift(G24,2.5,z)[1] for z in(2,1,0)))
t=[r for r in rows('tips.csv') if r['hot']=='0']; q=np.array([float(r['sdist']) for r in t]); say('shared distance term of Gontcharov et al.: mean absolute size %.3f mag, mean with sign %+.3f mag'%(abs(q).mean(),q.mean()))
for n in('6366','5139'):
    p,e=X[n]; E=math.hypot(e,5,2); d=1e3/(p-2.5); say(f'NGC {n}: parallax {p:.1f} +- {e:.1f}; minus 2.5: D = {d:.2f} +- {d*E/(p-2.5):.2f} kpc; expected {1e3/float(C[n]["d_bv"]):.1f} (BV21)'+(f', {1e3/float(C[n]["d_g"]):.1f} (isochrones)' if C[n]['d_g'] else ''))
with open(DATA+'scale_shift.csv','w',newline='') as f: w=csv.writer(f); w.writerow('set,clusters,offset_uas,e_offset_uas,s_mag,e_s_mag,chi2'.split(',')); w.writerows(T)
