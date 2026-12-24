# run_fits.py: every fit of the real bursts with share_fit; prints one RESULT line per fit
import re,sys,os,time
from share_common import *
R=rows(); S=rows(lambda r:r['strict']=='1'); O=old_rows(); z=lambda r:float(r['redshift'])
N=int(sys.argv[1]) if len(sys.argv)>1 else 100000
small=lambda r:'small host' in r['flags']
sim_tied='model=2 F=.165 h=30 nonoise=1'; sim_free='model=2 F=.165 amax=1.5 hs=0 hmin=10 hmax=60'
JOBS=[('main','68 bursts, all free',R,'disc_ne2001',FREE,N),('main_ne2025','68 bursts, all free, NE2025',R,'disc_ne2025',FREE,N),('strict','60 bursts (strict list), all free',S,'disc_ne2001',FREE,N),
 ('far','z above 0.2',[r for r in R if z(r)>=.2],'disc_ne2001',FREE,N),('near','z below 0.2',[r for r in R if z(r)<.2],'disc_ne2001',FREE,N),
 ('nomeerkat','without MeerKAT',[r for r in R if r['telescope']!='MeerKAT'],'disc_ne2001',FREE,N),('nosmall','without the small-host sample',[r for r in R if not small(r)],'disc_ne2001',FREE,N),
 ('after','first public after 25 September 2024',[r for r in R if r['public_before_2025_fit_was_posted']=='0'],'disc_ne2001',FREE,N)]
JOBS+=[(t.lower(),t+' alone',[r for r in R if r['telescope']==t],'disc_ne2001',FREE,N) for t in ('CHIME','ASKAP','DSA','MeerKAT')]
JOBS+=[('weight','68 bursts, with detection weight',R,'disc_ne2001',FREE+' sel=1',N//6),('F3','68 bursts, gas scatter F = 0.3',R,'disc_ne2001',FREE+' F=.3',N),('F1','68 bursts, gas scatter F up to 1',R,'disc_ne2001',FREE.replace('Fmax=.5','Fmax=1'),N),
 ('growth3','68 bursts, host growth 0 to 3',R,'disc_ne2001',FREE.replace('amax=1.5','amax=3'),N),('nogrowth','68 bursts, host part without growth',R,'disc_ne2001',FREE.replace('amax=1.5 ',''),N),
 ('sim','68 bursts, simulated gas scatter, mean tied, halo 30',R,'disc_ne2001',sim_tied,N//15),('simfree','68 bursts, simulated gas scatter, rest free',R,'disc_ne2001',sim_free,N//15),
 ('old','the 59 bursts of the 2025 fit, all free',O,'disc_ne2001',FREE,N),('all','all 127, all free',R+O,'disc_ne2001',FREE,N//2)]
for key,lab,L,disc,opt,n in JOBS:
    if len(sys.argv)>2 and key not in sys.argv[2:]: continue
    fn=os.path.join(TMP,'fit_%s.in'%key); k=write_list(fn,L,disc,sim='model=2' in opt); t0=time.time(); o=fit(fn,n,opt); m=re.match(r'n (\d+) ',o); assert m and int(m.group(1))==k,(key,k,o[:80])
    print('RESULT %s | %s | %s | %.0f s'%(key,lab,o,time.time()-t0),flush=True)
if len(sys.argv)<=2:        # cosmology with a Hubble constant of 73, same ordinary matter per volume
    fn=os.path.join(TMP,'fit_h73.in'); s=1/73.*67.66
    with open(fn,'w') as f:
        for r in R: f.write(' '.join([r['name'],r['telescope']]+['%.6g'%float(x) for x in [r['redshift'],r['dispersion'],r['disc_ne2001'],r['search_limit'],g_all(z(r),H0=73.,Ob=.04897*s*s)]])+'\n')
    print('RESULT h73 | 68 bursts, all free, Hubble constant 73 | %s'%fit(fn,N,FREE),flush=True)
    print('ALL FITS DONE',flush=True)
