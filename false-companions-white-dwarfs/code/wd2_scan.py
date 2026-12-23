"""RULE2 part A: which published orbits and accelerations of DR4 come from a velocity that Gaia used but does not publish or marks invalid. Reads data/dr4_*.csv only."""
import numpy as np,pandas as pd,os,sys
K=2*365.25*86400/1.495978707e8*np.pi/648e6     # mas/yr2 per (mas, mas/yr, km/s)
tt=np.linspace(-2.9,2.55,400); Bp=np.array([np.ones(400),tt]).T; Qb,_=np.linalg.qr(Bp); hh=tt*tt/2; hr=hh-Qb@(Qb.T@hh)
def kp(t,P,e,tp):
    m=2*np.pi*(t-tp)/P; E=m+e*np.sin(m); E=np.where(e>.8,np.pi*np.sign(np.sin(m))+0*m,E) if e>.8 else E
    m=np.mod(m+np.pi,2*np.pi)-np.pi; lo,hi=m-e-1e-9,m+e+1e-9
    for _ in range(50): c=(lo+hi)/2; g=c-e*np.sin(c)-m; lo=np.where(g<0,c,lo); hi=np.where(g<0,hi,c)
    E=(lo+hi)/2; return np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
def path(r,n=''):
    P,e,tp=r['period'+n]/365.25,r['eccentricity'+n],r['t_periastron'+n]/365.25
    if not np.isfinite(P+e+tp): return None
    X,Y=kp(tt,P,min(e,.98),tp); a,w,i,O=r['semi_major_axis'+n],np.radians(r['arg_periastron'+n]),np.radians(r['inclination'+n]),np.radians(r['pos_ascending_node'+n])
    if np.isfinite(a+w+i+O): c,s,C,S,ci=np.cos(w),np.sin(w),np.cos(O),np.sin(O),np.cos(i); A,B,F,G=a*(c*C-s*S*ci),a*(c*S+s*C*ci),a*(-s*C-c*S*ci),a*(-s*S+c*C*ci)
    else: A,B,F,G=[r[k+'_thiele_innes'+n] for k in 'abfg']
    return (B*X+G*Y,A*X+F*Y) if np.isfinite(A+B+F+G) else None
def mimic(p):
    o=[];ss=tot=0
    for q in p: y=q-Qb@(Qb.T@q); c=(y@hr)/(hr@hr); o.append(c); ss+=((y-c*hr)**2).sum(); tot+=(y**2).sum()
    return o[0],o[1],1-ss/max(tot,1e-30)
R=[]
for n in ('acc','acc_supp','low_acc','low_acc_supp','orb','orb_supp','low_orb','low_orb_supp','mul','mul_supp','low_mul','low_mul_supp'):
    f='data/dr4_%s.csv'%n
    if not os.path.exists(f) or open(f).read(3)=='ERR': print('MISSING',n); continue
    d=pd.read_csv(f,low_memory=False)
    for r in d.to_dict('records'):
        vu=r.get('rv_used_in_astrometry',np.nan)
        if not np.isfinite(vu if vu is not None else np.nan): vu=r['rv_source'] if np.isfinite(r['rv_source']) else np.nan
        guess=False
        if not np.isfinite(vu) and 'mul' in n and int(r['rv_used'] or 0)&2: vu=r['rv1']; guess=True     # table without the column: the velocity of all_source_rvs stands in
        P=[]
        if 'acceleration_ra' in r and np.isfinite(r['acceleration_ra']): P.append(('acc',r['acceleration_ra'],r['acceleration_dec'],r['acceleration_ra_error'],r['acceleration_dec_error'],1.))
        if 'period' in r and np.isfinite(r['period']):
            q=path(r); q2=path(r,'2') if 'period2' in r and np.isfinite(r['period2']) else None
            if q is not None:
                if q2 is not None: q=(q[0]+q2[0],q[1]+q2[1])
                a,b,r2=mimic(q); s=abs(np.hypot(a,b))/max(r['significance'],1e-3) if np.isfinite(r['significance']) else np.nan; P.append(('orb',a,b,s,s,r2))
        for k,a,b,ea,eb,r2 in P:
            mu=np.hypot(r['pmra'],r['pmdec']); ux,uy=r['pmra']/mu,r['pmdec']/mu
            R.append(dict(source_id=int(r['source_id']),table=n.replace('low_',''),type=r['solution_type'],kind=k,G=r['g'],bp_rp=r['bp_rp'],plx=r['parallax'],mu=mu,v_used=vu,guess=guess,v_pub=r['rv_pub'],e_pub=r['rv_pub_error'],v1=r['rv1'],e_v1=r['rv1_error'],valid=str(r['rv1_valid']).lower(),reason=r['rv1_reason'],signif=r['significance'],P=r.get('period',np.nan),unit=K*r['parallax']*mu,a_par=a*ux+b*uy,a_perp=-a*uy+b*ux,s_par=np.hypot(ea*ux,eb*uy),s_perp=np.hypot(ea*uy,eb*ux),R2=r2,ra=r['ra'],dec=r['dec']))
A=pd.DataFrame(R).drop_duplicates(['source_id','table','type','kind','a_par']); A.to_csv('data/scan_all.csv',index=False)
A['vref']=A.v_pub.fillna(0.); pub=A.v_pub.notna(); A['problem']=A.v_used.notna()&(A.v_used!=0)&(~pub|(A.valid=='false')|((A.v_used-A.v_pub).abs()>np.maximum(20,5*A.e_pub.fillna(0))))
def agree(A,v,ret=False):
    """v: used velocity per row"""
    af=A.unit*(v-A.vref); sg=np.sign(af); par=A.a_par*sg; af=abs(af); ang=np.degrees(np.arctan2(A.a_perp.abs(),par)); slop=np.where(A.v_pub.notna(),5.,60.)*A.unit; k=A.kind=='acc'
    c1=par>=3*A.s_par; c2=np.where(k,(par-af).abs()<=3*np.hypot(A.s_par,slop),(par/af).between(.5,1.6)); c3=np.where(k,(A.a_perp.abs()<=3*A.s_perp)|(ang<=15),(ang<=15)&(A.R2>=.5)); e=af>=.005
    return (e&c1&c2&c3) if not ret else (e&c1&c2&c3,af,par,ang)
ok,af,par,ang=agree(A,A.v_used,True); A['a_false'],A['par'],A['ang'],A['ok']=af,par,ang,ok&A.problem; T=A[A.problem&(A.a_false>=.005)].copy()
print('solutions read %d (stars %d); with a problem velocity %d; tested (effect >= 0.005) %d rows, %d stars'%(len(A),A.source_id.nunique(),A.problem.sum(),len(T),T.source_id.nunique())); print(T.groupby(['table','kind','ok']).size().to_string())
c='source_id table type G plx mu v_used v_pub v1 valid reason a_false par a_perp s_par ang R2 P signif ok'.split(); T=T.sort_values(['ok','a_false'],ascending=False); T.to_csv('data/scan_tested.csv',index=False); pd.set_option('display.width',300); print(T[c].head(int(sys.argv[1]) if len(sys.argv)>1 else 60).round(3).to_string(index=False))
rng=np.random.default_rng(7); n=np.array([agree(T,pd.Series(rng.permutation(T.v_used.values),index=T.index)).sum() for _ in range(2000)]); print('velocities permuted among the tested: mean %.2f, 95%% %d, max %d; share of permutations with as many as seen: %d of 2000'%(n.mean(),np.quantile(n,.95),n.max(),(n>=T.ok.sum()).sum()))
H=A[~A.problem&A.unit.notna()].copy(); pool=T.v_used.values; m=[]
for _ in range(300): m.append(agree(H,pd.Series(rng.choice(pool,len(H)),index=H.index)).sum())
print('healthy solutions %d given a random problem velocity: %.2f agree on average, i.e. %.2f percent; expected among %d tested: %.2f'%(len(H),np.mean(m),100*np.mean(m)/len(H),len(T),len(T)*np.mean(m)/len(H)))
