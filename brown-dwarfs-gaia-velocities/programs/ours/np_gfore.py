# RULE2 B, forecast: expected significance of the Gaia epoch velocities. Reads only times and errors
import sys; sys.path.insert(0,'code'); from np_samp import *
import csv
vis,el,B=load(); out={}
for s in json.load(open('data/ids16.json')):
    t=B[s]; r=el[(s,t['st'])]; g=[q for q in csv.DictReader(open(f'data/gaia_rv/{s}_blind.csv')) if q['rv_validity_flag']=='True' and q['outlier_status'] in('','None','False','0','NOT_OUTLIER') ]
    raw=list(csv.DictReader(open(f'data/gaia_rv/{s}_blind.csv'))); tt=np.array([F(q['obs_time_rv']) for q in g])+2455197.5; e=np.array([F(q['radial_velocity_error']) for q in g])
    if len(g)<3: print(s,'raw',len(raw),'usable',len(g),{q['outlier_status'] for q in raw},{q['rv_outlier_condition'] for q in raw}); out[s]=0; continue
    m0,Cm,K,ok,_=model(r,tt,np.random.default_rng(1),300); D=power(m0,Cm+np.diag(e**2)); Dn=power(m0,np.diag(e**2)); out[s]=float(D)
    print(s,'raw',len(raw),'usable',len(g),'median error %.2f km/s'%np.median(e),'K %.2f'%K,'D_G %.1f (orbit known: %.1f)'%(D,Dn),{q['outlier_status'] for q in raw},{q['rv_assumed_sb2'] for q in raw})
json.dump(out,open('data/gfore.json','w')); print('D_G over 5:',sum(v>5 for v in out.values()),'over 3:',sum(v>3 for v in out.values()))
