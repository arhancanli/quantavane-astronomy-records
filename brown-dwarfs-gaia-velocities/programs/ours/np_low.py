# all low-mass rows of nss_masses (m2_lower<0.08, astrometric), by source_id slices; a slice with a suspicious count is split
import sys,time,os; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
S=2**59; NS=int(sys.argv[1]); a0,a1=int(sys.argv[2]),int(sys.argv[3]); os.makedirs('data/low',exist_ok=True)
C="source_id,m1,m1_ref,combination_method,flag,m2,m2_lower,m2_upper,fluxratio_lower,fluxratio_upper,exoplanet_candidate_hrd_proba as pexo,lowmass_candidate_hrd_proba as plow"
for k in range(a0,a1):
    f=f'data/low/{NS}_{k}.csv'
    if os.path.exists(f): continue
    t=time.time(); lo,hi=S*12*k//NS,S*12*(k+1)//NS
    r=q(f"select {C} from gaiadr4.nss_masses where source_id>={lo} and source_id<{hi} and m2_lower<0.08 and combination_method not like 'SB%' and combination_method not like 'ECL%'",200000,4,100)
    n=len(r.splitlines())-1
    if r[:3]=='ERR' or any(n==2**p+d for p in range(9,18) for d in (-1,0,1)): print(k,'BAD',n,r[:90].replace('\n',' '),flush=True); time.sleep(5); continue
    open(f,'w').write(r); print(k,n,round(time.time()-t,1),flush=True)
print('RESULT low done',len(os.listdir('data/low')),'files')
