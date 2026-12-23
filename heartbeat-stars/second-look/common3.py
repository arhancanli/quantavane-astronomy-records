import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[k]='1'
import sys,json,csv,re,collections,numpy as np,warnings; warnings.filterwarnings('ignore')
W=os.path.dirname(os.path.abspath(__file__))+'/'; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; sys.path[:0]=[H+'code',W]   # H = folder with code/, results/, data/lc (light curves, made by code/hb_test.py), paper/stars.json (made by code/analyse.py)
import summary as S, hb_test as T
Q={r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))}; S.Q.update(Q)
R={(r:=json.loads(l))['id']:r for l in open(H+'results/new.jsonl')}; D={o['id']:o for o in json.load(open(H+'paper/stars.json'))}; C={r['gaia_dr4_source_id']:r for r in csv.DictReader(open(W+'catalogue_v2.csv'))}
def curve(i,nm): z=np.load(H+f'data/lc/{i}.npz'); return z['t'],z[nm].astype(float),z['sec']
