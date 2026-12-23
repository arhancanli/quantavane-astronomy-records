# the DR3 cluster fields that the archive cuts off after a minute: the stars of the DR4 field are asked in DR3 by number (neighbour table), then the same limits as before are applied to the DR3 values
import os,sys,re,math,csv,time,subprocess; H0=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H0)
from fetch2 import tsv,D,A3,q
t0=time.time(); seen=set(); names=[re.sub(r'\w+\.','',c.split(' as ')[-1]) for c in A3.split(',')]; B=','.join('s.'+c for c in A3.split(',')); test=sys.argv[1:2]==['test']
for r in sorted(tsv('cra_table2-4.tsv'),key=lambda r:os.path.getsize(D+'g/cl4_'+re.sub(r'\W','_',r['Cluster'])+'.csv') if int(r['recno'])<=34 else 0):
    if int(r['recno'])>34: continue
    cl=re.sub(r'\W','_',r['Cluster']); out=D+('ctrl_ids_' if test else 'g/cl3_')+cl+'.csv'
    if cl in seen or (test and cl!='Lynga_6') or os.path.exists(out): continue
    seen.add(cl); px=float(r['plxCl'])/1000; R=min(.6,math.degrees(10*px/1000)); a,d,pa,pd=(float(r[k]) for k in('RAJ2000','DEJ2000','pmRACl','pmDECl'))
    G={x['source_id']:float(x['gmag']) for x in csv.DictReader(open(D+f'g/cl4_{cl}.csv'))}; ids=sorted(G); best={}; bad=False
    for i in range(0,len(ids),1000):
        t=q(f"select n.source_id as id4,{B} from gaiadr4.dr3_neighbourhood n join gaiadr3.gaia_source s on s.source_id=n.dr3_source_id where n.source_id in ({','.join(ids[i:i+1000])})",f'tmp6_{cl}_{i}.csv',4)
        if not t: bad=True; break
        for x in t:
            k=x['id4']; u=abs(float(x['gmag'] or 99)-G[k])
            if k not in best or u<best[k][0]: best[k]=(u,x)
    if bad: print('FAILED',cl,flush=True); continue
    L={}
    for u,x in best.values():
        if not x['parallax'] or not x['pmra']: continue
        p,e=float(x['ra']),float(x['dec']); s=math.degrees(math.acos(min(1,math.sin(math.radians(e))*math.sin(math.radians(d))+math.cos(math.radians(e))*math.cos(math.radians(d))*math.cos(math.radians(p-a)))))
        if s<=R and abs(float(x['pmra'])-pa)<=1 and abs(float(x['pmdec'])-pd)<=1 and float(x['gmag'])<17.5: L[x['source_id']]=x
    with open(out+'.part','w') as fo:
        w=csv.DictWriter(fo,names,extrasaction='ignore'); w.writeheader(); w.writerows(L.values())
    os.rename(out+'.part',out); [os.remove(D+f'g/tmp6_{cl}_{i}.csv') for i in range(0,len(ids),1000)]; print(round(time.time()-t0),cl,'DR4 field',len(ids),'DR3',len(L),flush=True)
print('RESULT fetch6',round(time.time()-t0),flush=True)
if not test: subprocess.run([sys.executable,'-I',H0+'/fetchq.py']); print('RESULT all',flush=True)
