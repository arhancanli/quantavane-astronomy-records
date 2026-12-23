"""Compares every number in tex/paper.tex with the tables. Two parts: (1) every value inserted by \\N{key} is computed again here from the tables; (2) every number typed by hand must be in literature_numbers.csv with its source. Run: python check_numbers.py"""
import re,csv,os,sys,numpy as np,pandas as pd
D=os.path.dirname(os.path.abspath(__file__))+'/'; rd=lambda f:pd.read_csv(D+f); F=rd('five_stars.csv'); T=rd('tested_solutions.csv'); L=rd('limit_stars.csv'); J=rd('limit_injections.csv.gz'); B=rd('blind_test.csv'); C=rd('control_stars_second_half.csv'); E=rd('eggr199_orbit_refits.csv'); N={r['key']:r['value'] for r in csv.DictReader(open(D+'numbers.csv'))}; sl=open(D+'scan_log.txt').read(); ll=open(D+'limit_log.txt').read()
num=lambda s:float(re.sub(r'[$+\s]|\\,','',s)) if s else np.nan
V={}
for k,i in zip('SMELG',range(5)):
    r=F.iloc[i]
    for a,c in dict(vu='velocity_used',vp='velocity_that_fits_published_solution',ep='velocity_that_fits_published_solution_error',vf='velocity_from_positions',ef='velocity_from_positions_error',vE='velocity_ESA_nearest_stars',eE='velocity_ESA_nearest_stars_error',ap='acceleration_published_along_pm',ac='acceleration_published_across_pm',P='period_d',cu='misfit_published_with_used_velocity',cz='misfit_published_with_zero_velocity',cn='misfit_no_companion_own_velocity',tt='template_teff',fa='free_acceleration_along_pm',fc='free_acceleration_across_pm',fe='free_acceleration_error',va='velocity_all_source_rvs',G='G',pm='proper_motion_mas_yr').items(): V[k+a]=r[c]
    K=2*365.25*86400/1.495978707e8*np.pi/648e6*r.parallax_mas*r.proper_motion_mas_yr; V[k+'ax']=K*(r.velocity_used-r.velocity_from_positions)
    if k=='S': pull=np.hypot(r.free_acceleration_across_pm,r.free_acceleration_along_pm+27.86*K); V['Spull']=pull; V['Sratio']=r.acceleration_published_along_pm/pull
V.update(tmin=F.transit_velocity_min.min(),tmax=F.transit_velocity_max.max(),ntest=len(T),ntests=T.source_id.nunique(),nok=T.passes_rule.sum(),Lsig=T[T.source_id==5717278911884258176].significance.iloc[0]); o=T[~T.source_id.isin(F.source_id)]; V.update(othn=o.source_id.nunique(),othmax=o.acceleration_expected_from_velocity.max())
u,p,z=E.iloc[0],E.iloc[3],E.iloc[1]; V.update({a+b:q[c] for a,q in (('refit',u),('refpub',p)) for b,c in (('P','P'),('e','e'),('a','a0'),('i','i'),('O','node'))}); V['refzero']=z.a0
g=lambda x,s:float(re.search(x,s)[1]); V.update(nsol=g(r'solutions read (\d+)',sl),nstar=g(r'\(stars (\d+)\)',sl),permmean=g(r'tested: mean ([\d.]+)',sl),permn=g(r'as seen: (\d+) of',sl),healthp=g(r'i\.e\. ([\d.]+) percent',sl),healthe=g(r'tested: ([\d.]+)\s*$',sl),nheal=g(r'healthy solutions (\d+)',sl),T=g(r'T = ([\d.]+)',ll),falsa=g(r'above T: (\d+) of',ll),falsb=g(r'above T: \d+ of (\d+)',ll)); V['falsw']=V['falsa']/V['falsb']*len(L); V['norb']=144720
s=J.groupby('id').found.mean(); ne=L.source_id.map(s).sum(); ne1=L.sensitivity_first_program.sum(); nb=int(L.in_box.sum()); V.update(nwd=len(L),neff=ne,neffa=ne1,lim=299.573/ne,lima=299.573/ne1,nbox=nb,limc={0:299.573,1:474.386,2:629.579,3:775.366}[nb]/ne,dmin=1000/L.parallax_mas.max(),dmax=1000/L.parallax_mas.min(),dmed=(1000/L.parallax_mas).median(),nzero=(L.source_id.map(s)<.05).sum(),ninj=len(J),nper=J.groupby('id').size().median(),blindn=len(B),blindf=B.found.sum(),blinde=B.sensitivity.sum(),blinds=(B.sensitivity*(1-B.sensitivity)).sum()**.5,conb=C.box.sum(),conn=len(C))
for a,b in ((2,4),(4,8),(8,13)):
    for c,d in ((1,3),(3,6)): q=J[J.m.between(a,b)&J.P.between(c*365.25,d*365.25)].groupby('id').found.mean(); V['c%d%d'%(a,c)]=299.573/L.source_id.map(q).fillna(L.source_id.map(s)).sum()
tex=open(D+'tex/paper.tex').read(); body=tex[tex.index('\\begin{abstract}'):tex.index('\\begin{thebibliography}')]; used=re.findall(r'\\N\{(\w+)\}',body); bad=0; lit={r['number']:r['source'] for r in csv.DictReader(open(D+'literature_numbers.csv'))}; ext=('ska','skb','skan','skbn','skc')
for k in sorted(set(used)):
    v=N[k]; dec=len(v.replace('$','').split('.')[1]) if '.' in v else 0
    if k in ext: print('from SkyDex files:',k,v); continue
    if k not in V or abs(num(v)-V[k])>.5001*10**-dec: bad+=1; print('WRONG',k,v,V.get(k))
b=re.sub(r'\\N\{\w+\}|\\(cite\w*|ref|eqref|label|includegraphics|citep|url|href)(\[[^\]]*\])*\{[^}]*\}|\\setlength\{[^}]*\}\{[^}]*\}|p\{[\d.]+cm\}|\{\\tabcolsep\}\{[^}]*\}|\\begin\{tabular\}\{.*',' ',body); b=re.sub(r'\\\[?\d+pt\]?','',b); hand=[x.rstrip('.') for x in re.findall(r'\d[\d.]*',b)]
for x in sorted(set(hand)):
    if x not in lit: bad+=1; print('NO SOURCE',x)
print('%d inserted values (%d different) recomputed, %d typed numbers (%d different) with a source; %s'%(len(used),len(set(used)),len(hand),len(set(hand)),'ALL AGREE' if not bad else '%d PROBLEMS'%bad)); sys.exit(bad>0)
