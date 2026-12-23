# DR3 control data by a lighter way than fetch2.py. Same selections, same file names, same columns.
# giants: the DR3 numbers that the archive itself gave as neighbours (cg4_*.csv, column dr3_source_id) asked by number at the Gaia archive.
# cluster cones: the Gaia DR3 table I/355 of VizieR (Harvard mirror), which holds the official columns; one cone that also came from the archive is fetched for comparison.
import urllib.request,urllib.parse,csv,io,os,re,time,sys,math,threading,glob,subprocess
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fetch2 import D,tsv,A3,q
H={'User-Agent':'python-client'}; t0=time.time(); say=lambda *a: print(round(time.time()-t0),*a,flush=True)
M=dict(Source='source_id',RA_ICRS='ra',DE_ICRS='dec',ELAT='ecl_lat',Solved='astrometric_params_solved',Plx='parallax',e_Plx='parallax_error',pmRA='pmra',pmDE='pmdec',e_pmRA='pmra_error',e_pmDE='pmdec_error',nueff='nueff',pscol='pseudocolour',gofAL='gof',RUWE='ruwe',Gmag='gmag'); M['BP-RP']='bp_rp'
def cone(r,f):
    f=D+'g/'+f
    if os.path.exists(f): return
    px=float(r['plxCl'])/1000; R=min(.6,math.degrees(10*px/1000)); a,d,pa,pd=(float(r[k]) for k in('RAJ2000','DEJ2000','pmRACl','pmDECl'))
    P=[('-source','I/355/gaiadr3'),('-c',f'{a:.3f} {d:+.4f}'),('-c.rd',f'{R:.4f}'),('-out',','.join(M)),('Gmag','<17.5'),('pmRA',f'{pa-1:.3f}..{pa+1:.3f}'),('pmDE',f'{pd-1:.3f}..{pd+1:.3f}'),('-out.max','100000')]
    for k in range(4):
        try:
            x=urllib.request.urlopen(urllib.request.Request('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode(P),headers=H),timeout=280).read().decode(); L=[l for l in x.split('\n') if l.strip() and l[0]!='#']
            if len(L)<5 or 'Source' not in L[0]: raise RuntimeError('no table: '+x[-200:])
            h=[c.strip() for c in L[0].split('\t')]; w=csv.writer(open(f+'.part','w')); w.writerow([M[c] for c in h]); w.writerows([c.strip() for c in l.split('\t')] for l in L[3:]); os.rename(f+'.part',f); say('vizier',os.path.basename(f),len(L)-3); time.sleep(3); return
        except Exception as e: say('vizier retry',os.path.basename(f),str(e)[:160]); time.sleep(10*(k+1))
    say('vizier FAILED',f)
def viz():
    seen=set(); T=[r for r in tsv('cra_table2-4.tsv') if int(r['recno'])<=34]
    for r in T:
        cl=re.sub(r'\W','_',r['Cluster'])
        if cl in seen: continue
        seen.add(cl); cone(r,f'cl3_{cl}.csv')
        if cl=='NGC_7790': cone(r,'../ctrl_viz_NGC_7790.csv')
    say('RESULT vizier done')
def gea():
    N={}
    for f in sorted(glob.glob(D+'g/cg4_*.csv')):
        for r in csv.DictReader(open(f)): N.setdefault(r['dr3_source_id'],[]).append((r['dr2_source_id'],r['ad23'],r['dm23']))
    ids=sorted(N); say('DR3 numbers',len(ids))
    for i in range(0,len(ids),1000):
        o=f'cg3_{i//1000:03d}.csv'
        if os.path.exists(D+'g/'+o): continue
        R=q(f"select {A3} from gaiadr3.gaia_source where source_id in ({','.join(ids[i:i+1000])})",'tmp_'+o,4)
        if not R: continue
        with open(D+'g/'+o+'.part','w') as fo:
            w=csv.writer(fo); w.writerow(['dr2_source_id','ad23','dm23']+list(R[0]))
            for r in R:
                for m in sorted(set(N[r['source_id']])): w.writerow(list(m)+list(r.values()))
        os.rename(D+'g/'+o+'.part',D+'g/'+o); os.remove(D+'g/tmp_'+o); say('gea',o,len(R))
    say('RESULT gea giants done'); subprocess.run([sys.executable,'-I',os.path.join(os.path.dirname(os.path.abspath(__file__)),'fetchq.py')])
if __name__=='__main__':
    A=[threading.Thread(target=viz),threading.Thread(target=gea)]; [x.start() for x in A]; [x.join() for x in A]; say('RESULT fetch3 done')
