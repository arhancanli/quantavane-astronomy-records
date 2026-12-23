"""Second program for the cluster parallaxes, with other choices: plain median of the brighter stars, centre of motion found from the data, no field stars subtracted.  python code/cluster_parallax2.py [FOLDER]"""
import pandas as pd, numpy as np, os, sys
from tips_lib import DATA as R, LOGS
IN=os.path.join(sys.argv[1] if len(sys.argv)>1 else R+'gaia','')
cl=pd.read_csv(R+'clusters.csv').set_index('ngc'); rows=[]
for n,c in cl.iterrows():
    f=f'{IN}mem_dr4_{n}.csv'
    if not os.path.exists(f): continue
    d=pd.read_csv(f); d=d[(d.astrometry_origin=='all_source_astrometry')&(d.astrometric_gof_al.abs()<2.5)&(d.phot_g_mean_mag<17.2)&(d.ipd_frac_multi_peak==0)&d.nu_eff_used_in_astrometry.notna()]
    a=(d.ra-c.ra)*np.cos(np.radians(c.dec))*60; b=(d.dec-c.dec)*60; r=np.hypot(a,b); d=d.assign(r=r)[(r>1.5)&(r<max(8,3*c.rs))]
    x,y=d.pmra.median(),d.pmdec.median()
    for _ in range(8):
        k=np.hypot(d.pmra-x,d.pmdec-y); w=1.4826*np.median(k)/1.18; k2=k<1.5*w; x,y=d.pmra[k2].median(),d.pmdec[k2].median()
    d=d[np.hypot(d.pmra-x,d.pmdec-y)<1.5*w]; q=(d.parallax-d.tentative_parallax_bias).values*1e3; I=(d.r<d.r.median()).values; se=lambda v:1.2533*np.std(v)/len(v)**.5; cut=lambda v:v[abs(v-np.median(v))<5*1.4826*np.median(abs(v-np.median(v)))]; a1,a2=cut(q[I]),cut(q[~I]); m=np.median(q); s=1.4826*np.median(abs(q-m)); q=q[abs(q-m)<5*s]; rows.append((n,np.median(q),1.2533*np.std(q)/np.sqrt(len(q)),len(q),d.nu_eff_used_in_astrometry.median(),np.median(a1)-np.median(a2),np.hypot(se(a1),se(a2))))
p=pd.DataFrame(rows,columns=['ngc','plx','e','n','nu','inout','e_inout']).set_index('ngc'); first=pd.read_csv(R+'plx_dr4.csv').set_index('ngc'); j=p.join(first.add_suffix('1')); z=j.plx-j.plx1
S_=('clusters',len(p),'stars',int(p.n.sum()),'second minus first program: median %.2f, robust scatter %.2f, largest %.1f (NGC %d) uas'%(z.median(),1.4826*(z-z.median()).abs().median(),z.abs().max(),z.abs().idxmax()))
w=1/(p.e_inout**2+9); S_+=('| inner minus outer half of the stars by distance from the centre: %.1f +- %.1f uas (weighted mean, 3 uas added to each error)'%((p.inout*w).sum()/w.sum(),w.sum()**-.5),); t=j[['plx','e','n','plx1','e1','nu','inout','e_inout']].round(3); t.columns=['plx_program2','e_program2','n_program2','plx_program1','e_program1','median_effective_wavenumber','inner_minus_outer','e_inner_minus_outer']; t.to_csv(R+'plx_dr4_program2.csv')
print(*S_); open(LOGS+'cluster_parallax2.log','w').write(' '.join(map(str,S_))+'\n')
