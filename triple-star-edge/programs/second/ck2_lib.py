import csv,os,numpy as np
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','data','')
def f(x):
    try: return float(x)
    except: return np.nan
def mc(fm,M):  # companion mass from mass function fm=(a/plx)^3/P^2 = m^3/(M+m)^2
    m=np.full_like(M,0.1)
    for _ in range(200): m=np.cbrt(fm*(M+m)**2)
    return m
# limits as PERIOD ratios, coplanar unless cosi given. q=m3/(m1+m2)
def per(Y_ap,q): return Y_ap**1.5*(1+q)**-0.5   # a_out/a_in -> P_out/P_in
def MA01(eo,ei,q,i=0.): return per(2.8*((1+q)*(1+eo)/np.sqrt(1-eo))**.4*(1-.3*i/np.pi)/(1-eo),q)
def V22(eo,ei,q,i=0.):
    c=np.cos(i); em=np.sqrt(np.maximum(0,1-5/3*c*c)); et=np.maximum(ei,.5*em**2)
    Y=2.4*((1+q)/((1+et)*np.sqrt(1-eo)))**.4*((1-.2*et+eo)/8*(c-1)+1)   # peri_out/apo_in with e_in->et
    return per(Y*(1+et)/(1-eo),q)
def EK95(eo,ei,q,qin,i=0.):
    a=q**(-1/3); b=qin**(-1/3); Y=1+3.7/a-2.2/(1+a)+1.4/b*(a-1)/(a+1)   # as printed in Vynatheya 2022 eq 1
    return per(Y*(1+ei)/(1-eo),q)
def sample():
    V={r['source_id']:r for r in csv.DictReader(open(D+'val.csv'))}; G={r['source_id']:r for r in csv.DictReader(open(D+'gs.csv'))}; M={}
    for r in csv.DictReader(open(D+'ms.csv')): M.setdefault(r['source_id'],[]).append(r)
    S=[]
    for fn in('mo.csv','mo_supp.csv'):
        for r in csv.DictReader(open(D+fn)):
            if not r['solution_type'].startswith('Orb'): continue
            a,b=('','2') if f(r['period'])<f(r['period2']) else ('2','')   # a = inner
            g=lambda k,o: f(r[k+o])
            z=dict(id=r['source_id'],supp='supp' in fn,plx=f(r['parallax']),eplx=f(r['parallax_error']),nobs=f(r['astrometric_n_good_obs_al']))
            for t,o in(('i',a),('o',b)):
                z.update({'P'+t:g('period',o),'eP'+t:f(r['period%s_error'%o]),'e'+t:g('eccentricity',o),'ee'+t:f(r['eccentricity%s_error'%o]),'a'+t:g('semi_major_axis',o),'ea'+t:f(r['semi_major_axis%s_error'%o]),
                 'i'+t:g('inclination',o),'ei'+t:f(r['inclination%s_error'%o]),'O'+t:g('pos_ascending_node',o),'eO'+t:f(r['pos_ascending_node%s_error'%o]),'w'+t:g('arg_periastron',o),'T'+t:g('t_periastron',o)})
            v=V.get(z['id'],{}); z['strict']=v.get('strict_sample')=='true'; z['hill']=f(v.get('hill_ratio')); z['dbic1']=f(v.get('dbic_k1')); z['mi']=f(v.get('mass_inner')); z['mo']=f(v.get('mass_outer'))
            z['G']=f(G.get(z['id'],{}).get('phot_g_mean_mag')); z['ruwe']=f(G.get(z['id'],{}).get('ruwe'))
            m=[f(x['m1']) for x in M.get(z['id'],[]) if np.isfinite(f(x['m1']))]; z['m1']=m[0] if m else np.nan
            S.append(z)
    K=S[0].keys(); T={k:np.array([z[k] for z in S]) for k in K}
    m1=np.where(np.isfinite(T['m1']),T['m1'],0.7); T['M1']=m1
    yr=365.25; T['M2']=mc((T['ai']/T['plx'])**3/(T['Pi']/yr)**2,m1); T['M3']=mc((T['ao']/T['plx'])**3/(T['Po']/yr)**2,m1+T['M2'])
    T['q']=T['M3']/(m1+T['M2']); T['qin']=np.minimum(T['M2']/m1,m1/T['M2']); T['R']=T['Po']/T['Pi']
    c=lambda s: np.cos(np.radians(T['ii']))*np.cos(np.radians(T['io']))+s*np.sin(np.radians(T['ii']))*np.sin(np.radians(T['io']))*np.cos(np.radians(T['Oi']-T['Oo']))
    T['J1'],T['J2']=np.degrees(np.arccos(np.clip(c(1),-1,1))),np.degrees(np.arccos(np.clip(c(-1),-1,1))); T['Jmin']=np.minimum(T['J1'],T['J2'])
    return T
def pick(T,a_sig=5,ep=.1,ee=.15,strict=None,freq=False,Pomax=4000):
    k=(T['ai']>a_sig*T['eai'])&(T['ao']>a_sig*T['eao'])&(T['ePo']<ep*T['Po'])&(T['ePi']<ep*T['Pi'])&(T['eeo']<ee)&(T['Po']<Pomax)&(T['plx']>0)
    if strict: k&=T['strict']
    if freq: k&=(1/T['Pi']-1/T['Po']>.0015)
    return k
