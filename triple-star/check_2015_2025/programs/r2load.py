# referee check2: own loader. Works in BJD_TDB-2457000 (btjd). No code of the claim used.
import csv,numpy as np,os
D=os.path.expanduser('DATA/')
def load(name):
    L=[l for l in open(D+name+'.csv') if not l.startswith('#')]
    R=list(csv.DictReader(L)); out={}
    ok=[r for r in R if r['flux'] not in('','nan') and r['flux_err'] not in('','nan')]
    f=lambda k:np.array([float(r[k]) for r in ok])
    out['t']=f('bjd')-2457000; out['f']=f('flux'); out['e']=f('flux_err'); out['q']=f('quality').astype(int); out['mag']=f('mag'); out['lim']=np.array([float(r['limit'] or 'nan') for r in ok])
    out['cam']=np.array([r['camera'] for r in ok]); out['b']=np.array([r['band'] for r in ok]); out['fld']=np.array([r['field'] for r in ok]); out['img']=np.array([r['camera']+'_'+r['image_num'] for r in ok]); out['n']=len(R)
    return out
