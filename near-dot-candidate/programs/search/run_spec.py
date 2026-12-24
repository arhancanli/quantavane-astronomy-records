import json,glob,os,csv,sys; sys.path.insert(0,'.'); import numpy as np; from specan import analyse,verdict
import warnings; warnings.filterwarnings('ignore')
E={r['gaia_dr4']:(float(r['EBV']) if r['EBV'] else 0.) for r in csv.DictReader(open('candidates.csv'))} ; T=[]
def show(tag,o): v=verdict(o); print(f"{tag:46s} z={o['z']:.3f} buv={o['b_uv']:5.1f} bopt={o['b_opt']:5.1f} ew={o.get('ew',np.nan):5.0f} fw={o.get('fwhm',np.nan):5.0f} dec={o.get('dec',np.nan):5.1f}>{o.get('dec_min',np.nan):4.1f} n2={o.get('n2_all',np.nan):.2f} dchi={o.get('dchi',np.nan):6.0f} v={o.get('vabs',np.nan):5.0f} ewa={o.get('ewabs',np.nan):4.1f} o3hb={o.get('o3_hb',np.nan):4.1f} nev={o.get('nev_sn',np.nan):4.1f} | {v}"); o['tag']=tag; o['verdict']=v; T.append(o)
if sys.argv[1]=='dots':
    for f in sorted(glob.glob('../lrd/spec/*.npz')):
        d=np.load(f,allow_pickle=True); w=np.r_[d['wB'],d['wR'],d['wZ']]; y=np.r_[d['fB'][0],d['fR'][0],d['fZ'][0]].astype(float); 
        o=np.argsort(w,kind='stable'); w,y=w[o],y[o]; s=np.array([1.48*np.median(abs(np.diff(y[max(0,i-60):i+60])))/1.41 for i in range(0,len(y),40)]); iv=1/np.maximum(np.interp(np.arange(len(y)),np.arange(0,len(y),40),s),1e-6)**2; show(os.path.basename(f)[:-4],analyse(w,y,iv,float(d['z'][0]),float(d['ebv'][0])))
else:
    for f in sorted(glob.glob(sys.argv[1]+'/*.npz')):
        d=np.load(f); i=os.path.basename(f).split('_')[0]; z=float(d['z'])
        if len(sys.argv)>3 and i in json.loads(sys.argv[3]): z=json.loads(sys.argv[3])[i]
        show(os.path.basename(f)[:-4][:46],analyse(d['w'],d['f'],d['iv'],z,E.get(i,0.)))
json.dump(T,open(sys.argv[2],'w'),default=float); print('RESULT',len(T))
