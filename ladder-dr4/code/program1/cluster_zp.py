"""Test 1: bright minus faint members of the same cluster. usage: cluster_zp.py dr3|dr4 [unblind]"""
import csv,glob,json,sys,numpy as np
from scipy.optimize import minimize
D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
def F(x):
    try:return float(x)
    except: return np.nan
Zt=[l.split(',') for l in open(D+'z5_200720.txt') if l.strip()]; J=[int(x) for x in Zt[0][1:]];K=[int(x) for x in Zt[1][1:]]
G5=np.array([float(l[0]) for l in Zt[2:]]); Q5=np.array([[float(x) for x in l[1:]] for l in Zt[2:]])
Zt6=[l.split(',') for l in open(D+'z6_200720.txt') if l.strip()]; J6=[int(x) for x in Zt6[0][1:]];K6=[int(x) for x in Zt6[1][1:]]
G6=np.array([float(l[0]) for l in Zt6[2:]]); Q6=np.array([[float(x) for x in l[1:]] for l in Zt6[2:]])
def z_l21(G,nu,sb,six=False):
    g,Q,j,k=(G6,Q6,J6,K6) if six else (G5,Q5,J,K)
    c=[np.ones_like(nu),np.clip(nu-1.48,-.24,.24),np.clip(1.48-nu,0,.24)**3,np.minimum(0,nu-1.24),np.maximum(0,nu-1.72)]
    b=[np.ones_like(sb),sb,sb**2-1/3]
    i=np.clip(np.digitize(G,g)-1,0,len(g)-2); h=np.clip((G-g[i])/(g[i+1]-g[i]),0,1)
    return sum(((1-h)*Q[i,m]+h*Q[i+1,m])*c[j[m]]*b[k[m]] for m in range(len(j)))
def load(rel,pre='gaia/cl'):
    """dict dr3_id -> (rho uas, sigma uas, G, bprp, Z, ok)"""
    out={}
    for f in sorted(glob.glob(D+pre+'_'+rel+'_*.csv')):
        for r in csv.DictReader(open(f)):
            p=1e3*F(r['parallax']);e=1e3*F(r['parallax_error']);g=F(r['phot_g_mean_mag']);c=F(r['bp_rp'])
            if rel=='dr3':
                six=r['astrometric_params_solved']=='95'; nu=F(r['pseudocolour'] if six else r['nu_eff_used_in_astrometry'])
                if not np.isfinite(p) or not np.isfinite(nu): continue
                z=float(z_l21(np.array([g]),np.array([nu]),np.array([np.sin(np.radians(F(r['ecl_lat'])))]),six)[0]); ok=F(r['ruwe'])<1.4
                if g<6: z=float(z_l21(np.array([6.]),np.array([nu]),np.array([np.sin(np.radians(F(r['ecl_lat'])))]),six)[0])
            else:
                z=1e3*F(r['tentative_parallax_bias']); gof=F(r['astrometric_gof_al'])
                ok=np.isfinite(z) and np.isfinite(p) and r['unreliable_astrometry'].lower() not in('true','t','1') and gof<5 and r['astrometry_origin']=='all_source_astrometry'
                nu=F(r['nu_eff_used_in_astrometry'])
                sid=r['sid']
                if sid in out and out[sid][6]<=F(r['angular_distance']): continue
            out[r['sid']]=(p-z,1.1*e,g,c,z,bool(ok and np.isfinite(e)),F(r.get('angular_distance',0)))
    return out
def cluster_means(S,ast,lo=13.5,hi=17.,nmin=15):
    P={}
    for c,L in S.items():
        v=np.array([ast[i][:3] for i,k in L if k=='f' and i in ast and ast[i][5] and lo<=ast[i][2]<hi])
        if len(v)<nmin: continue
        k=np.ones(len(v),bool)
        for _ in range(5):
            med=np.median(v[k,0]) if _==0 else np.average(v[k,0],weights=1/s[k]**2)
            s=np.sqrt(v[:,1]**2+(5*(med/1e3)**2)**2+5**2); k2=abs(v[:,0]-med)<3.5*s
            if (k2==k).all() and _>0: break
            k=k2
        if k.sum()<nmin: continue
        w=1/s[k]**2; m=(w*v[k,0]).sum()/w.sum(); chi=(w*(v[k,0]-m)**2).sum()/(k.sum()-1)
        P[c]=(m,(1/w.sum())**.5*max(1,chi**.5),int(k.sum()),chi)
    return P
def ml(d,s,x0=None):
    """core N(delta, s^2+x^2) + outliers N(delta,(150)^2+s^2); returns delta, x, f"""
    def nl(q):
        de,lx,lf=q; x=np.exp(lx); f=1/(1+np.exp(-lf)); v=s**2+x**2; vo=s**2+150**2
        return -np.log((1-f)*np.exp(-.5*(d-de)**2/v)/np.sqrt(v)+f*np.exp(-.5*(d-de)**2/vo)/np.sqrt(vo)+1e-300).sum()
    r=minimize(nl,x0 if x0 is not None else [np.median(d),np.log(8.),-2.],method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-4,maxiter=900))
    return r.x
def shift(rows,nb=200,seed=0):
    """rows: list (cluster,d,s). delta and bootstrap-over-clusters error"""
    c=np.array([r[0] for r in rows]);d=np.array([r[1] for r in rows]);s=np.array([r[2] for r in rows])
    if len(d)<8: return np.nan,np.nan,np.nan,np.nan,len(d),0
    x=ml(d,s); u,inv=np.unique(c,return_inverse=True); gi=[np.nonzero(inv==i)[0] for i in range(len(u))]; rng=np.random.default_rng(seed); B=[]
    for _ in range(nb):
        k=np.concatenate([gi[i] for i in rng.integers(0,len(u),len(u))]); B.append(ml(d[k],s[k],x)[0])
    B=np.array(B); return x[0],(np.percentile(B,84)-np.percentile(B,16))/2,float(np.exp(x[1])),1/(1+np.exp(-x[2])),len(d),len(u)
def sample():
    S={}
    for r in csv.DictReader(open(D+'cluster_stars.csv')): S.setdefault(r['cluster'],[]).append((r['dr3_id'],r['kind']))
    return S
def bright(S,ast,P):
    out=[]
    for c,L in S.items():
        if c not in P: continue
        m,e,_,_=P[c]
        for i,k in L:
            if k=='b' and i in ast and ast[i][5]:
                r,s,g,col,z,_,_=ast[i]; out.append((c,r-m,np.sqrt(s**2+e**2+(5*(m/1e3)**2)**2),g,col,m,z,i))
    return out
if __name__=='__main__':
    rel=sys.argv[1]; S=sample(); ast=load(rel); off=0.; lab=''
    if rel=='dr4' and 'unblind' not in sys.argv: off=json.load(open(D+'.blind.json'))['delta_uas']; lab=' BLINDED'
    P=cluster_means(S,ast); print(rel+lab,'stars',len(ast),'pass',sum(v[5] for v in ast.values()),'clusters',len(P),'median cluster error %.1f uas, faint chi2/n %.2f'%(np.median([v[1] for v in P.values()]),np.median([v[3] for v in P.values()])))
    B=bright(S,ast,P); T=[]
    boxes=[('PRIMARY 6-10.8, 1.0-2.2',6,10.8,1.,2.2),('red  6-8',6,8,1.,2.2),('red  8-9',8,9,1.,2.2),('red  9-10',9,10,1.,2.2),('red  10-10.8',10,10.8,1.,2.2),('red  10.8-11.5',10.8,11.5,1.,2.2),('red  6-11 (Flynn)',6,11,1.,9.),('mid  6-10.8 0.6-1.0',6,10.8,.6,1.),('blue 6-10.8 <0.6',6,10.8,-1,.6),('blue 10.8-11.5 <0.6',10.8,11.5,-1,.6)]
    for n,a,b,c0,c1 in boxes:
        R=[x for x in B if a<=x[3]<b and c0<=x[4]<c1]; o=shift([(x[0],x[1]+off,x[2]) for x in R]); T.append((n,)+o)
        print('%-24s delta %+6.1f +- %.1f uas  extra scatter %.0f  outliers %.2f  stars %d in %d clusters'%((n,)+o))
    # null: faint against fainter
    P2=cluster_means(S,ast,14.5,17,12); R=[]
    for c,L in S.items():
        if c in P2:
            for i,k in L:
                if k=='f' and i in ast and ast[i][5] and 13.5<=ast[i][2]<14.5: R.append((c,ast[i][0]-P2[c][0],np.sqrt(ast[i][1]**2+P2[c][1]**2+(5*(P2[c][0]/1e3)**2)**2)))
    print('C4 null 13.5-14.5 vs 14.5-17: %+.1f +- %.1f  scatter %.0f f %.2f  n %d in %d'%shift(R,60))
    json.dump(dict(rel=rel,blinded=bool(lab),table=T),open(D+f'cluster_zp_{rel}.json','w'))
