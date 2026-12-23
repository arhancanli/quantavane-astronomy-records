# the rest of the control data, one query at a time at the Gaia archive: UBC 231 in DR4 at the right place, the missing DR3 cones as asynchronous jobs (the quick interface cuts them off after a minute), then the quasars
import os,sys,re,math,time,subprocess,urllib.request,urllib.parse; H0=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H0)
from fetch2 import tsv,D,A3
U='https://gea.esac.esa.int/tap-server/tap/async'; H={'User-Agent':'python-client'}; t0=time.time()
def job(sql,f):
    if os.path.exists(D+'g/'+f): return
    for k in range(3):
        try:
            r=urllib.request.urlopen(urllib.request.Request(U,urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',PHASE='RUN',QUERY=sql)).encode(),H),timeout=90); u=r.geturl(); t=time.time(); p=''
            while time.time()-t<1500:
                try: p=urllib.request.urlopen(urllib.request.Request(u+'/phase',headers=H),timeout=60).read().decode().strip()
                except Exception: p='?'
                if p in('COMPLETED','ERROR','ABORTED'): break
                time.sleep(5)
            if p!='COMPLETED': raise RuntimeError(p)
            d=urllib.request.urlopen(urllib.request.Request(u+'/results/result',headers=H),timeout=300).read().decode(); open(D+'g/'+f,'w').write(d); print(round(time.time()-t0),f,d.count('\n')-1,flush=True); return
        except Exception as e: print(round(time.time()-t0),'retry',f,str(e)[:200],flush=True); time.sleep(10*(k+1))
    print('FAILED',f,flush=True)
subprocess.run([sys.executable,'-I',H0+'/fetch4.py','4'])
seen=set(); T=[r for r in tsv('cra_table2-4.tsv') if int(r['recno'])<=34]; T.sort(key=lambda r:r['Cluster']!='UBC 231')
for r in T:
    cl=re.sub(r'\W','_',r['Cluster'])
    if cl in seen: continue
    seen.add(cl)
    if cl=='UBC_231': r=dict(r,RAJ2000='115.551',DEJ2000='-26.305')
    px=float(r['plxCl'])/1000; R=min(.6,math.degrees(10*px/1000)); a,d,pa,pd=(float(r[k]) for k in('RAJ2000','DEJ2000','pmRACl','pmDECl'))
    job(f"select {A3} from gaiadr3.gaia_source where 1=contains(point(ra,dec),circle({a},{d},{R:.4f})) and pmra between {pa-1} and {pa+1} and pmdec between {pd-1} and {pd+1} and phot_g_mean_mag<17.5",f'cl3_{cl}.csv')
print('RESULT cones',round(time.time()-t0),flush=True)
subprocess.run([sys.executable,'-I',H0+'/fetchq.py']); print('RESULT fetch5',flush=True)
