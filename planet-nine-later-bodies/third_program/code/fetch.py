import json,urllib.request,urllib.parse,time,sys,os
def g(u,p):
    import subprocess
    r=subprocess.run(['curl','-sS','-m','110','-A','python-client',u+'?'+urllib.parse.urlencode(p)],capture_output=True); return json.loads(r.stdout)
    r=urllib.request.Request(u+'?'+urllib.parse.urlencode(p),headers={'User-Agent':'python-client'}); return json.loads(urllib.request.urlopen(r,timeout=110).read())
F='spkid,full_name,pdes,name,epoch,equinox,e,a,q,i,om,w,ma,tp,per,sigma_a,sigma_e,sigma_q,sigma_i,sigma_om,sigma_w,sigma_tp,sigma_ma,condition_code,data_arc,n_obs_used,first_obs,last_obs,H,class,two_body,soln_date'
f='data/all.json'
if not os.path.exists(f):
    d=g('https://ssd-api.jpl.nasa.gov/sbdb_query.api',{'fields':F,'sb-cdata':json.dumps({'AND':['a|GT|28','q|GT|28']}),'full-prec':'1'}); json.dump(d,open(f,'w'))
    d2=g('https://ssd-api.jpl.nasa.gov/sbdb_query.api',{'fields':F,'sb-cdata':json.dumps({'AND':['e|GE|1','q|GT|28']}),'full-prec':'1'}); json.dump(d2,open('data/hyper.json','w')); print('hyperbolic with q>28:',d2.get('count'))
d=json.load(open(f)); print('count',d['count'],len(d['data']),d.get('signature'))
ix={k:n for n,k in enumerate(d['fields'])}; L=[r for r in d['data'] if float(r[ix['a']])>120 and float(r[ix['q']])>39.5]
print('loose list',len(L)); os.makedirs('data/obj',exist_ok=True)
for r in L:
    k=r[ix['pdes']]; p='data/obj/'+k.replace(' ','_')+'.json'
    if os.path.exists(p): continue
    try: json.dump(g('https://ssd-api.jpl.nasa.gov/sbdb.api',{'sstr':k,'cov':'mat','discovery':'1','full-prec':'1','alt-des':'1'}),open(p,'w'))
    except Exception as e: print('FAIL',k,e)
    time.sleep(.7)
print('objects on disk',len(os.listdir('data/obj')))
