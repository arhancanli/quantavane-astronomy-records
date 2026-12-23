# quasars of Gaia-CRF4 in DR4, summed on the archive's side in 48 pieces of the sky (the single large query of fetchq.py is cut off). Weights and limits as in fin.py: gof<4, |p| < 5 sqrt((1.05 e)^2 + 0.03^2)
import os,sys,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fetch2 import q
S=2**57; t0=time.time()
def ask(a,b,tag,depth=0):
    sql=f"""select k,gb,lq,cr,count(*) as n,sum(w) as sw,sum(w*p) as swp,sum(w*w*p*p) as sw2p2 from (select floor(abs(g.b)) as k,floor(g.phot_g_mean_mag) as gb,floor(g.l/90) as lq,c.in_crf4 as cr,1/(g.parallax_error*g.parallax_error) as w,g.parallax-g.tentative_parallax_bias as p,g.parallax_error as e from gaiadr4.gaia_crf4 c join gaiadr4.gaia_source g on g.source_id=c.source_id where c.source_id between {a} and {b-1} and g.phot_g_mean_mag<20 and g.astrometric_gof_al<4 and g.astrometry_origin='all_source_astrometry') t where abs(p)<5*sqrt(1.1025*e*e+0.0009) group by k,gb,lq,cr"""
    r=q(sql,f'qa_{tag}.csv',2)
    if r: print(round(time.time()-t0),tag,len(r),sum(int(x['n']) for x in r),flush=True); return
    if depth<2 and '--one' not in sys.argv:
        s=(b-a)//4; [ask(a+i*s,a+(i+1)*s,f'{tag}_{i}',depth+1) for i in range(4)]
import csv,collections
D=os.path.abspath(os.environ.get('WORK','work'))+'/program2/g/'; C=collections.Counter(int(r['source_id'])//S for f in ('cep4_0.csv','cc4.csv') for r in csv.DictReader(open(D+f))); O=[i for i,_ in C.most_common()]+[i for i in range(48) if i not in C]; print('pieces with HST or cluster Cepheids first:',C.most_common(),flush=True)
for i in O: ask(i*S,(i+1)*S,f'{i:02d}')
print('RESULT quasars',round(time.time()-t0),flush=True)
