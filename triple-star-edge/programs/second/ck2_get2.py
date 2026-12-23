import sys; sys.path.insert(0,sys.argv[1]); from ck2_tap import q
import csv
D=sys.argv[1]+'/../data/'
ids=[r['source_id'] for s in('','_supp') for r in csv.DictReader(open(D+f'mo{s}.csv')) if r['solution_type'].startswith('Orb')]
print(len(ids),flush=True)
for nm,cols,tab in(('gs','source_id,phot_g_mean_mag,bp_rp,ruwe,rv_nb_transits,radial_velocity,radial_velocity_error,l,b','gaia_source'),('ms','*','nss_masses'),('mss','*','nss_masses_supp')):
    out=[]
    for k in range(0,len(ids),300):
        r=q(f"SELECT {cols} FROM gaiadr4.{tab} WHERE source_id IN ({','.join(ids[k:k+300])})")
        if r.startswith('ERR'): print(nm,k,r[:300],flush=True); continue
        L=r.splitlines(); out+=L if not out else L[1:]
    open(D+nm+'.csv','w').write('\n'.join(out)+'\n'); print(nm,len(out)-1,out[0][:200] if out else '',flush=True)
