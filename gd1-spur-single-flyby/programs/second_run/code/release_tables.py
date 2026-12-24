"""Tables for the release, from data/*.npz and m2.py. Run after the eight flyby runs and m2.py open."""
import sys,os,glob,json,csv; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, m2; from dl_common import H; from fam2_read import wq,chance
R=H+'/../../tables/'; w=lambda n,h,rows: (lambda f:(csv.writer(f).writerow(h),csv.writer(f).writerows(rows),f.close()))(open(R+n,'w',newline=''))
A,B,a,b=m2.data(); s=m2.sub(B,m2.box(B)); P={r['gaia_dr3_source_id']:float(r['probability']) for r in csv.DictReader(open(H+'/data/spur_table.csv'))}
w('spur_box_all_stars.csv','gaia_dr3_source_id ra dec phi1 height_deg G along across along_err across_err cov probability'.split(),[[s['id'][i],'%.6f'%s['ra'][i],'%.6f'%s['dec'][i],'%.3f'%s['p1'][i],'%.3f'%s['d'][i],'%.2f'%s['g'][i],'%.4f'%s['D1'][i],'%.4f'%s['D2'][i],'%.4f'%s['v1'][i]**.5,'%.4f'%s['v2'][i]**.5,'%.6f'%s['v12'][i],'%.3f'%P.get(s['id'][i],0.)] for i in np.argsort(s['p1'])])
far=(np.abs(B['d'])>1.9)&(np.abs(B['d'])<4.2); w('off_stream_stars.csv',['along','across'],[['%.3f'%x,'%.3f'%y] for x,y in zip(B['D1'][far],B['D2'][far])])
k=(np.abs(A['D1'])<np.hypot(.25,2*np.sqrt(A['v1'])))&(np.abs(A['D2'])<np.hypot(.12,2*np.sqrt(A['v2'])))&(A['p1']>-60)&(A['p1']<-15)&(np.abs(A['d'])<2.6); w('stars_moving_with_stream.csv',['phi1','height_deg','G'],[['%.3f'%x,'%.3f'%y,'%.2f'%z] for x,y,z in zip(A['p1'][k],A['d'][k],A['g'][k])])
w('printed_curves_2019_fig4.csv',['model','phi1','along','across'],[[n,'%.3f'%x,'%.4f'%y,'%.4f'%z] for n in 'ABC' for x,y,z in zip(*m2.curve(n))])
w('stream_track.csv',['phi1','mu_along','mu_across'],[['%.1f'%x,'%.4f'%np.polyval(a,x+37),'%.4f'%np.polyval(b,x+37)] for x in np.arange(-60,-14.9,1.)])
rows=[]; col='galaxy seed weight time_Gyr bx_pc by_pc vx_kms vy_kms log_mass log_radius_pc shift_Myr picture_lnL spur_from spur_to along_m34.5 along_m31.5 along_m28.5 along_m33.7 along_m30.0 dist_m34.5 dist_m31.5 dist_m28.5 across_m34.5 across_m31.5 across_m28.5 across_m30.0 dVr_m33.7 chance'.split(); summ=[]
for g in('log19','modern'):
    for f in sorted(glob.glob(H+f'/data/fam2_{g}_[1-4].npz')):
        q=np.load(f); W=q['W']/q['W'].sum(); O=q['O'].astype(float); X=q['X']; p=chance(O); N=np.random.default_rng(int(f[-5])).multinomial(4000,W/W.sum()*(1-1e-12)); keep=np.where(N)[0]; ok=p>.0027; v=np.abs(O[:,19])<1; ess=lambda z: z.sum()**2/(z**2).sum() if z.sum()>0 else 0
        summ.append([g,f[-5],int(q['n']),'%.0f'%ess(W),'%.5f'%W[ok].sum(),'%.0f'%ess(W[ok]),'%.0f'%ess(W[v]),'%.5f'%(W[ok&v].sum()/W[v].sum()),*['%.3f'%x for x in wq(O[:,5],W,[.16,.5,.84])],*['%.0f'%(1e3*x) for x in wq(O[:,10],W,[.16,.5,.84])]])
        rows+=[[g,f[-5],'%.5f'%(N[i]/4000),*['%.4g'%x for x in X[i]],'%.2f'%q['L'][i],'%.2f'%O[i,1],'%.2f'%O[i,2],*['%.3f'%O[i,j] for j in range(4,9)],*['%.0f'%(1e3*O[i,j]) for j in(9,10,11)],*['%.3f'%O[i,j] for j in(14,15,16,18)],'%.2f'%O[i,19],'%.2e'%p[i]] for i in keep]
w('flybys.csv',col,rows); w('flyby_runs.csv','galaxy seed draws effective share_agree effective_agree effective_dVr1 share_agree_dVr1 along16 along50 along84 dist16 dist50 dist84'.split(),summ); json.dump(json.load(open(H+'/data/fam2_result.json')),open(R+'flyby_summary.json','w'),indent=1); print('RESULT tables',len(rows),[os.path.basename(f)+' %d kB'%(os.path.getsize(f)/1e3) for f in glob.glob(R+'*')])
# motion.csv: the numbers of m2_open.log (first column) and of the check (check2/offset.log)
import re; rows=[]; L=open(H+'/data/m2_open.log').read(); K=open(H+'/check2/offset.log').read()
def own(t): m=re.search(re.escape(t)+r'\s+stars\s+(\d+) of them with one motion ([\d.]+) \| along ([+-][\d.]+) \+- ([\d.]+) across ([+-][\d.]+) \+- ([\d.]+) \| own scatter ([\d.]+) ([\d.]+)',L); return m.groups()
def chk(t): m=re.search(re.escape(t)+r'\s+n=\s*(\d+) stream stars ([\d.]+)\s+along ([+-][\d.]+) \+- ([\d.]+)\s+across ([+-][\d.]+) \+- ([\d.]+)',K); return m.groups()[1:]
for n,t,u in(('spur','CLEAN SPUR 0.62..1.85 deg','clean spur d 0.62..1.85'),('piece 1','  phi1 -36.0..-33.0','phi1<-33'),('piece 2','  phi1 -33.0..-30.0','-33..-30'),('piece 3','  phi1 -30.0..-26.5','-30..-26.5'),('bright G<19.3','  G<19.3','G<19.3'),('faint G>=19.3','  G>=19.3','G>=19.3')): rows.append([n,*own(t),*chk(u)])
w('motion.csv','what stars_in_box with_common_motion along along_err across across_err scatter_along scatter_across check_with_common_motion check_along check_along_err check_across check_across_err'.split(),rows); print('motion table',len(rows))
