"""Ground velocities of four candidates (APOGEE DR17, VizieR III/286; LAMOST DR11, VizieR V/162) against the orbit of Gaia DR4. Nothing is fitted.
Input: one VizieR answer per star (vz/GAIA_NUMBER.tsv) and the orbits of Gaia DR4 (orbits.csv). Output: results/ground_velocities.csv, results/ground_orbits.csv"""
import csv,os,math,sys,statistics as st
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; VZ='./'; OUT=R+'release/results/'
N={'467247125611947904':'81755546','2892392575274649344':'117771474','1380673144890260992':'39832354','1830498294007202304':'396021058'}
def f(x):
    try: return float(x)
    except Exception: return float('nan')
def tables(p):
    """VizieR answer: {table: [rows]}"""
    o={}; name=None; head=None
    for l in open(p,errors='replace'):
        l=l.rstrip('\n')
        if l.startswith('#Name:'): name=l[6:].strip(); head=None
        elif l.startswith('#') or not l.strip(): continue
        elif head is None: head=l.split('\t'); k=0
        elif k<2: k+=1          # line of units, line of dashes
        else: v=l.split('\t'); o.setdefault(name,[]).append(dict(zip(head,[x.strip() for x in v]+['']*len(head))))
    return o
def angle(jd,q):
    """true anomaly; time of closest approach counted from J2017.5"""
    M=2*math.pi*(((jd-2457936.875-q['t'])/q['P'])%1); E=M if q['e']<.8 else math.pi
    for _ in range(60): E-=(E-q['e']*math.sin(E)-M)/(1-q['e']*math.cos(E))
    return 2*math.atan2(math.sqrt(1+q['e'])*math.sin(E/2),math.sqrt(1-q['e'])*math.cos(E/2)),M/2/math.pi
def vel(jd,q,K=None): nu,ph=angle(jd,q); w=math.radians(q['w']); return q['g']+(q['K'] if K is None else -K)*(math.cos(nu+w)+q['e']*math.cos(w))
Q={}
for r in csv.DictReader(open(VZ+'orbits.csv')):
    if r['source_id'] in N and r['solution_type'] in('SB1','SB2','AstroSpectroSB1') and r['source_id'] not in Q: Q[r['source_id']]=dict(gaia_dr4=r['source_id'],tic=N[r['source_id']],type=r['solution_type'],P=f(r['period']),t=f(r['t_periastron']),e=f(r['eccentricity']),w=f(r['arg_periastron']),K=f(r['semi_amplitude_primary']),K2=f(r['semi_amplitude_secondary']),g=f(r['center_of_mass_velocity']))
X=[]
def add(i,survey,date,jd,v,err,snr,flag,note): q=Q[i]; X.append(dict(gaia_dr4=i,tic=N[i],survey=survey,date=date,jd='%.3f'%jd,velocity_kms='%.2f'%v,velocity_err_kms='' if err!=err else '%.2f'%err,gaia_orbit_kms='%.1f'%vel(jd,q),gaia_orbit_second_star_kms='%.1f'%vel(jd,q,q['K2']) if q['type']=='SB2' else '',signal_to_noise='%.0f'%snr,flag=flag,note=note))
for i in N:
    T=tables(VZ+'vz/'+i+'.tsv')
    for a in sorted(T.get('III/286/allvis',[]),key=lambda a:a['JD']):
        b=int(a['SFlag']); add(i,'APOGEE DR17','%.2f'%f(a['JD']),f(a['JD']),f(a['VHelio']),f(a['e_RV']),f(a['SNR']),' '.join(x for x,k in(('broad lines',17),('velocity rejected',19),('velocity suspect',20),('persistence',9),('persistence',11)) if b>>k&1),'')
    for a in T.get('V/162/dr11sl',[]): add(i,'LAMOST DR11 low resolution',a['Obs.Date'],f(a['MJD'])+2400000.5+.625,f(a['RV']),f(a['e_RV']),float('nan'),'','only the date is known, so the predicted value is uncertain')
    G={}
    for a in T.get('V/162/dr11m',[]): G.setdefault(a['Obs.Date'],[]).append(a)
    for d,L in sorted(G.items()):
        v=[x for x in (f(a[k]) for a in L for k in('RVb1','RVr1','RVbr1','RVlasp1')) if x==x and abs(x)<900]; tm=[f(a['LMJM'])/1440-8/24+2400000.5 for a in L if f(a['LMJM'])==f(a['LMJM'])]; sn=st.median([f(a['snr']) for a in L if a['coadd']=='0'])
        if v: add(i,'LAMOST DR11 medium resolution',d,st.mean(tm) if tm else f(L[0]['MJD'])+2400000.5+.625,st.median(v),1.4826*st.median([abs(x-st.median(v)) for x in v]),sn,'','median and scatter of the %d printed velocities of this night'%len(v) if sn>10 else 'not used: signal too weak, full moon, velocity of the moonlight')
for n,L in(('ground_velocities.csv',X),('ground_orbits.csv',[dict(gaia_dr4=q['gaia_dr4'],tic=q['tic'],orbit_type=q['type'],period_d=q['P'],t_closest_days_after_J2017_5=q['t'],ecc=q['e'],omega_deg=q['w'],K1_kms=q['K'],K2_kms='' if q['K2']!=q['K2'] else q['K2'],centre_kms=q['g']) for q in Q.values()])): w=csv.DictWriter(open(OUT+n,'w',newline=''),list(L[0]),lineterminator='\n'); w.writeheader(); w.writerows(L); print(n,len(L))
for x in X: print(x['tic'],x['survey'][:20],x['date'],x['velocity_kms'],x['velocity_err_kms'],x['gaia_orbit_kms'],x['gaia_orbit_second_star_kms'],x['signal_to_noise'],x['flag'],x['note'][:40])
print('RESULT ground')
