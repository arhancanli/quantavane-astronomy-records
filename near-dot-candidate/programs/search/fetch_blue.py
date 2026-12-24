"""BP coefficients for objects whose file and row are known already. usage: bpget.py IDS MAXMB  -> main_bp.jsonl"""
import sys,json,os,time; sys.path[:0]=['./']
import fetch_spectra as f
D='./'; loc={}
for l in open(D+'main.jsonl'): d=json.loads(l); loc[d['source_id']]=d.get('loc')
o=D+'main_bp.jsonl'; done={json.loads(l)['source_id'] for l in open(o)} if os.path.exists(o) else set(); w=open(o,'a'); n=0; t=time.time(); ids=[x.split()[0] for x in open(sys.argv[1])]
for s in ids:
    if s in done or not loc.get(s): continue
    if f.B[0]/1e6>float(sys.argv[2]): print('byte limit'); break
    u,size,k,r=loc[s]
    try:
        q=f.F(u.split(f.TAB+'/')[1],size); b=q.listrow(k,'bp_coefficients',r); w.write(json.dumps(dict(source_id=s,bp=b))+'\n'); w.flush(); n+=1
    except Exception as e: print('ERR',s,repr(e)[:120],flush=True)
    if n%10==1: print(n,'%.1f MB %.0f s'%(f.B[0]/1e6,time.time()-t),flush=True)
print('RESULT bp new',n,'asked',len(ids),'%.1f MB %.0f s'%(f.B[0]/1e6,time.time()-t),flush=True)
