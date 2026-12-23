"""Third program's own reader of data/catalogue_rows.csv (written from the claim's text). Writes sample_ref.csv and lists."""
import csv,math,os,sys
H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,'..','data','catalogue_rows.csv')
def g(r,k):
    try: return float(r[k])
    except: return math.nan
nan=math.nan; ok=lambda x:x==x
rows=[]
for r in csv.DictReader(open(D)):
    P,m,R=g(r,'orbital_period'),g(r,'mass'),g(r,'radius')
    if not(ok(P) and ok(R)) or 'Transit' not in r['detection_type']: continue
    em=[abs(g(r,k)) for k in('mass_error_min','mass_error_max') if ok(g(r,k))]; em=max(em)/m if em and ok(m) and m>0 else nan
    er=[abs(g(r,k)) for k in('radius_error_min','radius_error_max') if ok(g(r,k))]; er=sum(er)/len(er)/R if er and R>0 else nan
    Ms,Rs,T,a,e,b=[g(r,k) for k in('star_mass','star_radius','star_teff','semi_major_axis','eccentricity','impact_parameter')]
    a0=(Ms*(P/365.25)**2)**(1/3) if ok(Ms) else nan
    if not ok(a): a=a0
    ec=e if ok(e) else 0
    F=Rs**2*(T/5772)**4/a**2/math.sqrt(1-min(ec,.95)**2) if ok(Rs) and ok(T) and ok(a) else nan
    rows.append(dict(name=r['name'],st=r['planet_status'],P=P,M=m,em=em,R=R,er=er,Ms=Ms,Rs=Rs,T=T,a=a,a0=a0,e=e,b=b,F=F,age=g(r,'star_age'),feh=g(r,'star_metallicity'),upd=r['updated'],mt=r['mass_measurement_type'],disc=r['discovered']))
cb=('kepler-16 ','kepler-34','kepler-35','kepler-38','kepler-47','kepler-64','kepler-413','kepler-453','kepler-1647','kepler-1657','kepler-1661','toi-1338','bebop')
def cut(x,pmin=15,pmax=1e9):
    return x['st']=='Confirmed' and pmin<x['P']<=pmax and .3<=x['M']<=13 and x['em']<.5 and x['er']<.12 and x['F']<147 and not x['age']<.2 and not (ok(x['b']) and x['b']+.10276*x['R']/x['Rs']>1) and not x['name'].lower().startswith(cb)
S=[x for x in rows if cut(x)]
C=[x for x in rows if cut(x,1,10)]; C2=[x for x in rows if cut(x,10,15)]
if __name__=='__main__':
    w=csv.DictWriter(open(H+'/../data/third_sample.csv','w'),fieldnames=list(S[0])); w.writeheader(); w.writerows(S)
    print('main sample',len(S),'| control P 1-10 d same cuts',len(C),'| 10-15 d',len(C2))
    print('control:',', '.join('%s %.2f/%.2f P%.1f F%.0f'%(x['name'],x['R'],x['M'],x['P'],x['F']) for x in C)[:1800])
    print('no radius/mass error pairs? ages known',sum(ok(x['age']) for x in S),'feh known',sum(ok(x['feh']) for x in S),'b known',sum(ok(x['b']) for x in S),'e known',sum(ok(x['e']) for x in S))
    print('a disagrees with Kepler law by >5%:',[(x['name'],round(x['a'],3),round(x['a0'],3)) for x in S if abs(x['a']/x['a0']-1)>.05])
    big=[x for x in rows if x['P']>15 and x['R']>1.2 and x['R']<3 and x not in S]
    print('P>15 d, R 1.2-3, NOT in the sample:'); 
    for x in sorted(big,key=lambda x:-x['R']): print('  %-22s %-10s R%.2f er%.2f M%.2f em%.2f P%.1f F%.0f age%.2f b%.2f'%(x['name'],x['st'],x['R'],x['er'],x['M'],x['em'],x['P'],x['F'],x['age'],x['b']))
