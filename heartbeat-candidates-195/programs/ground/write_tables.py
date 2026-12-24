"""Writes the results of the comparison with ground velocities as plain tables: one line per star (both papers), one line per night, one line per orbit. Reads the files of nights_and_verdicts.py and class_and_foreign_orbits.py; nothing is fitted here."""
import os,sys,csv,pickle,numpy as np
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; C3='./'; OUT=R+'release/results/'
M=pickle.load(open(C3+'main.pkl','rb')); CL=pickle.load(open(C3+'class.pkl','rb')); T=list(csv.DictReader(open(C3+'ground_velocities_256.csv'))); G={r['gaia_dr4']:r for r in T}
os.chdir(C3); sys.argv=['x']; exec(open('r3.py').read())     # only for the orbits ORB and the function kep
W={'FOLLOWS':'follows','LEANS':'leans','SAYS NOTHING':'says nothing','AGAINST':'against','NOT TESTED':'none','DOUBT':'says nothing'}; V=('FOLLOWS','FOLLOWS, CENTRE MOVED','LEANS','SAYS NOTHING','AGAINST','DOUBT')
def wr(n,L): w=csv.DictWriter(open(OUT+n,'w',newline=''),list(L[0]),lineterminator='\n'); w.writeheader(); w.writerows(L); print(n,len(L))
NAME={'APOGEE':'APOGEE DR17','APSUS':'APOGEE DR17','LMRS':'LAMOST DR11 medium','LLRS':'LAMOST DR11 low','GALAH':'GALAH DR4','RAVE':'RAVE DR6'}
rows=[]; nights=[]; orbits=[]
fix=lambda s:s.replace('LMRS','LAMOST medium').replace('LLRS','LAMOST low')
for r in T:
    k=r['gaia_dr4']; t=CL['tab'].get(k,{}); n=sum(t.values()); why=r['reason']
    if r['verdict']=='DOUBT': why='by the rule a doubt on one night; the only spectrum is spoiled and was set aside by hand'
    d=dict(gaia_dr4=k,tic=r['tic'],name=r['name'],list={'195':'this paper','61':'first paper'}[r['list']],orbit_type=r['orbit'],ground_velocities=W[r['verdict']],verdict_by_the_rule=r['verdict'].lower().replace('not tested','none'),usable_nights=r['nights'],surveys=fix(r['surveys']),nights_cut=fix(r['nights_cut']),fit_probability=r['fit_probability'],share_of_other_clocks=r['clock_share'],centre_shift_kms=r['centre_shift_kms'],rms_kms=r['rms_kms'],change_predicted_kms=r['change_predicted_kms'],own_against_foreign_orbit='%.4g'%(CL['L1'][k]/CL['L0'][k]) if k in CL['L1'] else '',with_flagged_apogee_nights=r['verdict_with_apogee_suspect_visits'].lower(),reason=why)
    d.update({'foreign_orbits_'+v.lower().replace(', ','_').replace(' ','_'):t.get(v,0) if n else '' for v in V}); rows.append(d)
    s=M['S'].get(k)
    if not s: continue
    o=ORB[k]['q']; orbits.append(dict(gaia_dr4=k,tic=r['tic'],orbit_type=ORB[k]['ty'],hot_or_broad='yes' if s['hot'] else 'no',period_d=repr(float(o[0])),t_closest_jd=repr(float(o[1])),ecc=repr(float(o[2])),omega_deg=repr(float(o[3])),K1_kms=repr(float(o[4])),K2_kms='' if o[6]!=o[6] else repr(float(o[6])),centre_kms=repr(float(o[5]))))
    one=lambda t,w=1:'%.1f'%kep(np.array([t]),o,0.,w)[0]
    for i,u in enumerate(s['U']): nights.append(dict(gaia_dr4=k,tic=r['tic'],survey=NAME[u[0]],jd='%.4f'%u[1],velocity_kms='%.3f'%u[2],velocity_minus_zero_point_kms='%.3f'%s['y'][i],error_used_kms='%.4f'%s['s'][i],gaia_orbit_kms=one(u[1]),gaia_orbit_second_star_kms=one(u[1],2) if ORB[k]['ty']=='SB2' else '',signal_to_noise='%.0f'%u[5],used='yes',reason=''))
    pk={round(F(a['JD']),2):(F(a['RVcomp1']),F(a['RVcomp2'])) for a in tabs(D+k+'.tsv').get('III/286/allvis',({},[]))[1] if int(a['Ncomp'] or 0)>1}
    for c in s['C']: nights.append(dict(gaia_dr4=k,tic=r['tic'],survey=NAME[c[0]],jd='%.4f'%c[1],velocity_kms='' if c[2]!=c[2] else '%.3f'%c[2],velocity_minus_zero_point_kms='',error_used_kms='',gaia_orbit_kms=one(c[1]),gaia_orbit_second_star_kms=one(c[1],2) if ORB[k]['ty']=='SB2' else '',signal_to_noise='',used='no',reason=('two peaks: %.1f and %.1f'%pk[round(c[1],2)] if c[3]=='two peaks' and round(c[1],2) in pk else c[3]).replace('flag 20','APOGEE: velocity suspect').replace('flag 19','APOGEE: velocity rejected')))
wr('ground_stars_256.csv',rows); wr('ground_nights.csv',nights); wr('ground_orbits.csv',orbits); print('RESULT ground2')
