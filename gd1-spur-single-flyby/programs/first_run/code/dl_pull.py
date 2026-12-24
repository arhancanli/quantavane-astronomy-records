"""DR4 rows for the photometric GD-1 sample of TPW25 (their CMD_cut, Pan-STARRS colours; their membership number is NOT used). Pre-cut on DR3 motion is wide (1.6 and 1.1 mas/yr + 3 errors). Nothing is printed about motions."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from tapr_darklump import q; from dl_common import H
D=np.genfromtxt(H+'/data/tpw_strip.txt'); ID=[l.split()[0] for l in open(H+'/data/tpw_strip.txt')]; p1,p2,g,r,m1,m2,e1,e2,P=D[:,1:].T
k=(P>.6)&(np.abs(p2+.4)<2.6); c=np.polyfit(p1[k],p2[k],4); k=(P>.6)&(np.abs(p2-np.polyval(c,p1))<.45); c=np.polyfit(p1[k],p2[k],4); d=p2-np.polyval(c,p1)
t1=np.polyfit(p1[k],m1[k],4); t2=np.polyfit(p1[k],m2[k],4); e=np.hypot(e1,e2)/2**.5
s=(p1>-61)&(p1<-14)&(np.abs(d)<4.2)&(e<.6)&(np.abs(m1-np.polyval(t1,p1))<1.6+3*e1)&(np.abs(m2-np.polyval(t2,p1))<1.1+3*e2); ids=[ID[i] for i in np.where(s)[0]]
np.savez(H+'/data/track_dr3.npz',c=c,t1=t1,t2=t2); print('to ask',len(ids),flush=True); f=H+'/data/dr4_strip.csv'; done=set()
if os.path.exists(f): done={l.split(',')[0] for l in open(f)}
ids=[i for i in ids if i not in done]; o=open(f,'a'); cols='source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,ruwe,astrometric_excess_noise,ipd_frac_multi_peak,visibility_periods_used,unreliable_astrometry'
for i in range(0,len(ids),400):
    t=q(f"select n.dr3_source_id,n.angular_distance,{','.join('s.'+x for x in cols.split(','))} from gaiadr4.dr3_neighbourhood n join gaiadr4.gaia_source s on s.source_id=n.source_id where n.dr3_source_id in ({','.join(ids[i:i+400])})",9000)
    if t.startswith('ERR'): print(t[:200]); break
    L=t.strip().split('\n')
    if not done and i==0: o.write(L[0]+'\n')
    o.write('\n'.join(L[1:])+'\n'); o.flush()
    if i%4000==0: print(i,len(L)-1,flush=True)
o.close(); n=len({l.split(',')[0] for l in open(f)})-1; print('RESULT dr3 stars answered',n,'missing now',len(ids)+len(done)-1-n if done else len(ids)-n)
