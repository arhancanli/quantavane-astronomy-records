"""Gaia DR4 epoch photometry of the twelve stars plus comparison stars from the same small files (bulk mirror, range requests)."""
import sys,json,time
sys.path.insert(0,'../../common')
import gaia_epoch as ge, pyarrow.parquet as pq, pyarrow as pa, csv, math
H='./'
st=list(csv.DictReader(open(H+'blind.csv'))); g=[r for r in csv.DictReader(open(H+'data/gaia_field.csv'))]
c=math.cos(math.radians(60.55)); T={}
for r in st:
    b=min(g,key=lambda q:math.hypot((float(q['ra'])-float(r['ra_deg']))*c,float(q['dec'])-float(r['dec_deg']))); T[int(b['source_id'])]=r['label']
G={int(r['source_id']):float(r['phot_g_mean_mag'] or 99) for r in g}; reg={}; rows=[]
COL=['source_id','transit_id','g_n_obs','g_obs_time','g_flux','g_flux_error','g_mag','bp_obs_time','bp_flux','bp_flux_error','rp_obs_time','rp_flux','rp_flux_error','transit_acq_flags','transit_proc_flags']
tab='Photometry/EpochPhotometry'; out={}; mb=0
for s in T:
    for rg,p,size in ge.files(tab):
        if ge.name(s).startswith(rg): reg.setdefault((p,size),[]).append(s)
print('files',len(reg)); 
for (p,size),L in reg.items():
    f=ge.RF(ge.B+tab+'/'+p,size); pf=pq.ParquetFile(pa.PythonFile(f,'r')); md=pf.metadata; cs=next(i for i in range(md.num_columns) if md.row_group(0).column(i).path_in_schema=='source_id')
    for k in range(md.num_row_groups):
        q=md.row_group(k).column(cs).statistics; want=[s for s in L if q is None or q.min<=s<=q.max]
        if not want: continue
        t=pf.read_row_group(k,columns=['source_id']).column(0).to_pylist()
        cid=[]
        for x in t:
            if 14.8<G.get(x,99)<16.2 and x not in T and x not in cid: cid.append(x)
        cid=set(cid[::max(1,len(cid)//25)][:25]); comp=[i for i,x in enumerate(t) if x in cid]; idx=[i for i,x in enumerate(t) if x in want]+comp
        if not idx: continue
        if '--size' in sys.argv: print(p[-12:],k,'MB %.0f'%(sum(md.row_group(k).column(i).total_compressed_size for i in range(md.num_columns) if md.row_group(k).column(i).path_in_schema.split('.')[0] in COL)/1e6),'target rows',len(idx)-len(comp),'stars',len(set(t[i] for i in idx)&set(want)),'comp',len(cid)); continue
        D={}
        for c_ in COL: D[c_]=pf.read_row_group(k,columns=[c_]).column(0).take(pa.array(idx)).to_pylist(); f.c.clear()
        R=[dict(zip(COL,v)) for v in zip(*D.values())]
        for r in R: r['label']=T.get(r['source_id'],'comp'); rows.append(r)
        f.c.clear()
    mb+=f.got/1e6
    if f.got>4e5: print(p[-12:],'%.1f MB'%(f.got/1e6),len(rows),flush=True)
if rows: json.dump(rows,open(H+'data/gaia_epoch.json','w'),default=str)
print('RESULT',len(rows),'%.0f MB'%mb)
