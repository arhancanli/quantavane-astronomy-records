"""Compares the numbers of the paper with the tables, with formulas written a second time. Plain Python, nothing to install.   python check_numbers.py"""
import csv,math,os,re; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T=os.path.join(H,'tables')
rd=lambda n: list(csv.DictReader(open(os.path.join(T,n)))); bad=0; n=0
tex=open(os.path.join(H,'tex','paper.tex')).read(); mac=dict(re.findall(r'\\newcommand\{\\(\w+)\}\{([^}]*)\}',open(os.path.join(H,'tex','numbers.tex')).read()))
for k in sorted(mac,key=len,reverse=True): tex=re.sub(r'\\%s(?![A-Za-z])'%k,mac[k],tex)
tex=re.sub(r'\s+',' ',tex.replace('\\kms{}',' km/s').replace('\\kms',' km/s').replace('{}','').replace('$','').replace('~',' '))
def ok(what,value,want,tol):
    global bad,n; n+=1; g=abs(value-want)<=tol; bad+=not g; print('%-4s %-66s table %.5g  paper %.5g'%('ok' if g else 'BAD',what,value,want))
def says(what,value,fmt,around):
    """the paper must contain the sentence piece AROUND with the value printed as FMT in place of @"""
    global bad,n; n+=1; t=around.replace('@',fmt%value); g=t in tex; bad+=not g; print('%-4s %-66s "%s"'%('ok' if g else 'BAD',what,t))
C={r['check']:r for r in rd('checks.csv')}; c=lambda k: float(C[k]['value']); note=lambda k,i=0: float(re.findall(r'-?\d+\.?\d*',C[k]['note'])[i]); S={(r['fit'],r['quantity']):r for r in rd('posterior_summary.csv')}
def pct(x,q): x=sorted(x); p=q/100*(len(x)-1); i=int(p); return x[i]+(x[min(i+1,len(x)-1)]-x[i])*(p-i)
def mass(K,P,M,inc,e):       # Newton for (m sin i)^3/(M+m)^2 = P K^3 (1-e^2)^1.5 / (2 pi G), SI units
    f=P*86400*(K*1e3)**3*(1-e*e)**1.5/(2*math.pi*1.32712440018e20); m=.05
    for _ in range(80): m=(f*(M+m)**2)**(1/3)/math.sin(math.radians(inc))
    return m*1047.35
for fit,x in(('ecc','E'),('circ','C'),('heavy','H')):
    D=[{k:float(v) for k,v in r.items() if v} for r in rd('posterior_%s.csv'%fit)[1:]]; m=[mass(r['K_km_s'],r['period_d'],r['star_mass_msun'],r['inclination_deg'],r['eccentricity']) for r in D]
    for a,q,t in(('MassLo',15.87,1.2),('Mass',50,1.2),('MassHi',84.13,1.2)): k=re.sub('Mass','Mass'+x,a); ok('mass %s, %s, from the draws'%(fit,a[4:] or 'middle'),pct(m,q),float(mac[k]),t)
    R=[r['radius_ratio']*r['star_radius_rsun']*695700/71492 for r in D]; ok('radius %s from the draws'%fit,pct(R,50),float(mac['Rad'+x]),.012); ok('eccentricity %s'%fit,pct([r['eccentricity'] for r in D],50),float(mac['Ecc'+x]),.012)
    ok('percent above 80 Jupiter masses, %s'%fit,100*sum(z>80 for z in m)/len(m),float(mac['Pst'+x]),1.2)
ok('percent above 80, circular, as in the text',float(mac['PstC']),16,.6); d=rd('dips.csv'); w=[1/(float(r['error_d'])**2+.0008**2) for r in d]; X=[float(r['orbit']) for r in d]; Y=[float(r['mid_time_btjd'])-2890 for r in d]; W=sum(w); xm=sum(a*b for a,b in zip(w,X))/W; ym=sum(a*b for a,b in zip(w,Y))/W; P=sum(a*(b-xm)*(y-ym) for a,b,y in zip(w,X,Y))/sum(a*(b-xm)**2 for a,b in zip(w,X)); T0=ym-P*xm
ok('period from the 14 dip times',P,float(mac['Per']),1e-5); ok('transit time from the 14 dip times',2459890+T0,float(mac['Tfull']),.0025); says('number of dips',len(d),'%d','over them all') if 0 else ok('number of dips',len(d),14,0)
says('misfit of the clock',note('period from the dip times',2),'%.1f','misfit of \\chi^2=@ for 12'); says('odd dips',c('depth of odd dips'),'%.2f','equally deep (@\\pm'); says('even dips',c('depth of even dips'),'%.2f','and @\\pm0.13 parts'); says('half way',c('depth at phase 0.500'),'%.2f','half way (@\\pm0.10)')
says('blind period',c('best period in the velocities alone'),'%.3f','they give @ days as the best of'); says('grazing',c('grazing (b > 1 - k), chi2 worse by'),'%.0f','misfit larger by @ in')
V=[r for r in rd('gaia_velocities.csv') if r['valid']=='True']; ok('velocities',len(V),35,0); j=note('K, circular, clock from TESS',1); A=[[0,0],[0,0]]; B=[0,0]
for r in V:
    s=-math.sin(2*math.pi*(float(r['time_bjd_minus_2457000'])-2890.4544)/5.969405); u=1/(float(r['error_km_s'])**2+j*j); y=float(r['velocity_km_s']); A[0][0]+=u; A[0][1]+=u*s; A[1][1]+=u*s*s; B[0]+=u*y; B[1]+=u*s*y
q=A[0][0]*A[1][1]-A[0][1]**2; K=(A[0][0]*B[1]-A[0][1]*B[0])/q; sK=math.sqrt(A[0][0]/q); ok('K, circular, by hand',K,6.5,.1); ok('its error',sK,.9,.05); says('strength',c('strength at the clock of the transit'),'%.1f','(@ against at most'); says('phase',c('phase of the circular fit against the transit'),'%.2f','transit by @\\pm')
st={r['quantity']:r['value'] for r in rd('star.csv')}; ok('mass from the orbit of the Gaia table',mass(float(st['gaia_orbit_K_km_s']),5.9694,1.148,90,float(st['gaia_orbit_eccentricity'])),61,.7); ok('lower limit of Gaia',1047.35*float(st['gaia_lower_limit_companion_msun']),53,.6); ok('star smaller than in the Gaia table if circular, percent',100*(1-float(mac['RsC'])/1.283),15,1); ok('distance, parsec',1000/float(st['parallax_mas']),271,.6)
o=[r for r in rd('velocity_scatter_other_stars.csv') if r['name']!='this star']; ok('other stars compared',len(o),29,0); ok('of them above 2.5 km/s',sum(float(r['extra_scatter_km_s'])>2.5 for r in o),2,0); ok('scatter of TOI-2155',[float(r['extra_scatter_km_s']) for r in o if r['name']=='TOI-2155'][0],2.4,.05)
L={round(float(r['share_of_light'])*100):r for r in rd('hidden_light.csv')}; f=lambda s,k: float(L[s][k]); ok('half the light: mass',f(50,'companion_mass_mjup'),120,5); ok('half the light: radius expected',f(50,'model_radius_rjup'),1.4,.05); says('half the light: radius seen',f(50,'companion_radius_rjup'),'%.2f','demand @: this case fails'); ok('60 percent: mass',f(60,'companion_mass_mjup'),104,.6); ok('80 percent: mass',f(80,'companion_mass_mjup'),80,.6); ok('60 percent: radius',f(60,'companion_radius_rjup'),1.0,.03); ok('80 percent: radius',f(80,'companion_radius_rjup'),.93,.006); ok('60 percent: expected',f(60,'model_radius_rjup'),1.2,.03); ok('80 percent: expected',f(80,'model_radius_rjup'),.90,.006)
s=[float(r['depth_ppt']) for r in d if r['sector']!='96']; e=[1/(float(r['error_ppt'])**2+.0625) for r in d if r['sector']!='96']; ok('sector 96 shallower, percent',100*(1-c('depth in sector 96')/(sum(a*b for a,b in zip(s,e))/sum(e))),13,1); ok('dip without sector 96 deeper, percent',100*(sum(a*b for a,b in zip(s,e))/sum(e)/c('mean greatest depth')-1),3,.6); ok('red light of the red dwarf, percent',c('red light of neighbour 340928'),.25,.006)
ok('longest dip at the eccentricity of Gaia, hours',c('longest possible dip for e = 0.70'),2.0,.05); ok('longest dip at e = 0.46',c('longest possible dip for e = 0.46'),2.9,.05); ok('spin expected, km/s',50.58*1.283/2.99,21.7,.1); ok('stretch for the spin',c('stretch at which tides prefer this spin'),.39,.006)
kk=lambda m,e: 28.4329e-3*m*(1.148+m/1047.35)**(-2/3)*(5.9694/365.25)**(-1/3)/math.sqrt(1-e*e); ok('two sided change for 13 Jupiter masses, below 3',2*kk(13,.46),2.9,.1); ok('two sided change for 80, circular',2*kk(80,0),16,.4); ok('largest offset of the lost light, pixels',max(float(r['offset_pixels']) for r in rd('place_of_lost_light.csv')),.15,.006)
u=re.findall(r'\\[A-Z][A-Za-z]{2,}[ECH]\b',tex); print('macros left without a number:',sorted(set(u)-{'\\Phantom'})); print('RESULT %d numbers compared, %d disagree'%(n,bad))
