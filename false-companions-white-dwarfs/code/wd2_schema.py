import sys,time; sys.path.insert(0,'.'); from tapr import q
D='data/'
def run(n,s,m=5000,to=100):
    t=time.time(); r=q(s,m,4,to); open(D+n+'.csv','w').write(r); print(n,len(r.splitlines()),'%.0fs'%(time.time()-t),r[:120].replace('\n',' | ') if r[:3]=='ERR' else ''); return r
if __name__=='__main__':
    run('schema_tables',"select table_name,description from tap_schema.tables where schema_name='gaiadr4'")
    run('schema_rvcols',"select table_name,column_name,unit,description from tap_schema.columns where table_name like 'gaiadr4%' and (column_name like '%rv%' or column_name like '%radial_vel%' or column_name like '%accel%' or column_name like '%thiele%')")
    run('schema_allrvs',"select table_name,column_name,unit,description from tap_schema.columns where table_name like '%all_source_rv%'")
