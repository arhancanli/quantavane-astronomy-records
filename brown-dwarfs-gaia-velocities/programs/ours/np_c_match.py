# set C: which low-mass Gaia orbits have ground velocities in Soubiran 2018, HARPS (ESO, RVBank) or HIRES? no velocity is printed
import numpy as np,csv,glob,json,pickle,collections,sys,io,os
from scipy.spatial import cKDTree
sys.path.insert(0,'PATH_TO_TAP_HELPER'); from tapr import q
F=lambda x: float(x) if x not in ('',None,'NaN','null') else np.nan
JR=np.array([2,2,2,2,3,3,3,3,4,4,4,4]); JP=np.array([1,3,5,7,0,2,4,6,1,3,5,7]); NS=4096
def comp(v): 
    r=np.zeros_like(v)
    for b in range(13): r|=((v>>(2*b))&1)<<b
    return r
def place(sid):
    p=np.asarray(sid,dtype=np.int64)>>35; f=p//(NS*NS); r=p%(NS*NS); x=comp(r); y=comp(r>>1); jr=JR[f]*NS-x-y-1; z=np.empty(len(p)); nr=np.full(len(p),NS); ks=(jr-NS)&1
    a=jr<NS; nr[a]=jr[a]; z[a]=1-nr[a]**2/(3.*NS*NS); ks[a]=0; b=jr>3*NS; nr[b]=4*NS-jr[b]; z[b]=nr[b]**2/(3.*NS*NS)-1; ks[b]=0; c=~(a|b); z[c]=(2*NS-jr[c])*2./(3*NS)
    jp=(JP[f]*nr+x-y+1+ks)//2; jp=np.where(jp>4*nr,jp-4*nr,jp); jp=np.where(jp<1,jp+4*nr,jp); ph=(jp-(ks+1)*.5)*(np.pi/2/nr); return np.degrees(ph),np.degrees(np.arcsin(z))
src=list(csv.DictReader(open('data/el_src.csv')))[:300]; a,b=place([int(r['source_id']) for r in src]); dd=[np.hypot((x-F(r['ra']))*np.cos(np.radians(y)),y-F(r['dec']))*3600 for x,y,r in zip(a,b,src)]; print('check of the cell places: median %.0f, max %.0f arcsec'%(np.median(dd),max(dd)))
low={}
for f in glob.glob('data/low/96_*.csv'):
    for r in csv.DictReader(open(f)): low.setdefault(r['source_id'],r)
exo={r['source_id']:r for r in csv.DictReader(open('data/exo.csv')) if 'transit' not in r['solution_type'] or 'Orbital' in r['solution_type']}
ids=sorted(set(low)|set(exo)); ra,de=place([int(s) for s in ids]); print('low-mass orbits',len(low),'planet list',len(exo),'together',len(ids))
u=lambda a,b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
st=[]  # (list, name, ra, dec)
H=None
for l in open('data/rv/soub_rvstdcat.tsv'):
    if l[0]=='#' or not l.strip(): continue
    a=[x.strip() for x in l.rstrip('\n').split('\t')]
    if H is None: H=a; continue
    if a[0].isdigit(): d=dict(zip(H,a)); st.append(('SOU',d['ID'],F(d['_RA.icrs'] or d['RA_ICRS']),F(d['_DE.icrs'] or d['DE_ICRS'])))
S=pickle.load(open('data/stations.pkl','rb')); st+=[(s[0],s[1],s[2],s[3]) for s in S if s[0] in('RVB','ESO','HIR') and np.isfinite(s[2]) and len(s[4])>=3]; del S
print('stations',collections.Counter(s[0] for s in st)); t=cKDTree(u(np.array([s[2] for s in st]),np.array([s[3] for s in st]))); c=t.query_ball_point(u(ra,de),np.radians(140/3600)); cand={i:h for i,h in enumerate(c) if h}; print('orbits with a station within 140 arcsec',len(cand))
L=[ids[i] for i in cand]; G={}
for k in range(0,len(L),200):
    r=q("select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,parallax,ruwe,ipd_frac_multi_peak from gaiadr4.gaia_source where source_id in ("+','.join(L[k:k+200])+")",1000,4,120); 
    if r[:3]=='ERR': sys.exit(r[:200])
    for x in csv.DictReader(io.StringIO(r)): G[x['source_id']]=x
# proper motion is empty in gaia_source for many orbit stars: take it from the orbit table
P={}
for k in range(0,len(L),200):
    r=q("select source_id,ra,dec,pmra,pmdec,parallax from gaiadr4.nss_two_body_orbit where source_id in ("+','.join(L[k:k+200])+") and ra is not null",2000,4,120)
    if r[:3]=='ERR': sys.exit(r[:200])
    for x in csv.DictReader(io.StringIO(r)): P[x['source_id']]=x
out={}
for i,h in cand.items():
    s=ids[i]; g=P.get(s) or G.get(s)
    if not g or g['ra']=='': continue
    a,b=F(g['ra']),F(g['dec']); pa,pd=np.nan_to_num(F(g['pmra'])),np.nan_to_num(F(g['pmdec'])); m=[]
    for j in h:
        e=2015.5 if st[j][0]=='SOU' else None; best=9e9
        for ep in ([e] if e else [2000,2005,2010,2015.5,2017.5]):
            x=a+pa*(ep-2017.5)/3.6e6/np.cos(np.radians(b)); y=b+pd*(ep-2017.5)/3.6e6; best=min(best,3600*np.hypot((x-st[j][2])*np.cos(np.radians(y)),y-st[j][3]))
        if best<4: m.append((st[j][0],st[j][1],round(float(best),2)))
    if m: out[s]=dict(sid=s,ap='',m=m,G=F((G.get(s) or {}).get('phot_g_mean_mag')),known=exo.get(s,{}).get('known_system',''),cand=exo.get(s,{}).get('gaia_candidate_id',''),low=s in low)
json.dump(list(out.values()),open('data/xapC.json','w')); json.dump(G,open('data/srcC.json','w')); print('set C stars',len(out),'known planet hosts',sum(bool(o['known']) for o in out.values()),collections.Counter(tuple(sorted({m[0] for m in o['m']})) for o in out.values()).most_common(12))
A={o['sid'] for o in json.load(open('data/xap.json'))}|{o['sid'] for o in json.load(open('data/xapB.json'))}; print('also with APOGEE',len(set(out)&A)); print('RESULT cmatch')
