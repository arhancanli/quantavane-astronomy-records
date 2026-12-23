"""numbers.tex and the two tables of the paper from the result files. args: work folder, table folder, main folder (with data/), tex folder"""
import sys,json,csv,re,glob; W,OUT,L1,TX=sys.argv[1:5]; J=lambda n:json.load(open(W+'/'+n)); F=J('facts1.json'); G=J('grid.json'); N=J('nbody_fit.json'); K=J('kepler_rv.json'); P=J('profile.json'); M={}
def m(k,v,f='%s'): M[k]=(f%v).replace('-','$-$') if isinstance(v,(int,float)) else str(v)
B={}
for fn in glob.glob(W+'/boot_?.txt'):
    for l in open(fn): a=l.split(';'); B[a[0]]=[float(x) for x in a[1:6]]
r=lambda x:10**x
def edge(k,key): n,x,s=B[key][:3]; m(k+'N',int(n),'%d'); m(k,r(x),'%.2f'); m(k+'E',r(x)*2.3026*s,'%.2f'); m(k+'X',x,'%.3f'); m(k+'XE',s,'%.3f')
for k,key in(('Es','strict'),('Ea','without the flag'),('Eh','Pin above 30 d'),('El','Pin below 30 d'),('Eah','all, Pin above 30 d'),('Eal','all, Pin below 30 d')): edge(k,key)
for i,(a,b) in enumerate(((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.9))): edge('Bs'+'abcde'[i],'e_out %.1f to %.1f'%(a,b)); edge('Ba'+'abcde'[i],'all, e_out %.1f to %.1f'%(a,b))
q1,q2=B['Pin above 30 d'],B['Pin below 30 d']; m('Hsig',(q2[1]-q1[1])/(q1[2]**2+q2[2]**2)**.5,'%.1f'); m('EalLo',r(B['all, Pin below 30 d'][3]),'%.2f'); m('EalHi',r(B['all, Pin below 30 d'][4]),'%.2f')
m('NnTwo',F['n_two_orbits'],'%d'); m('NnStrict',F['n_strict'],'%d'); m('NnFirst',F['n_first'],'%d'); m('NnSec',F['n_strict8'],'%d'); m('NnAll',F['n_all8'],'%d')
m('Nseen',F['seen_below_089_second'],'%d'); m('NseenF',F['seen_below_089_first'],'%d'); m('Nrand',F['random_below_second'],'%.0f'); m('NrandW',F['random_below_weighted'],'%.0f'); m('NrandS',F['random_below_scaled'],'%.0f'); m('Nrandall',F['random_below_allpairs'],'%.0f')
rob=open(L1+'/data/results/robust.log').read(); q=re.search(r'^all +n (\d+) x0 (\S+).*gain (\S+) \| below -0.05: (\d+) vs (\S+),',rob,re.M); m('FxA',float(q[2]),'%.3f'); m('FrA',r(float(q[2])),'%.2f'); m('Frand',float(q[5]),'%.0f'); assert int(q[4])==F['seen_below_089_first']
ff=open(L1+'/data/results/formfit.log').read(); m('Fboot',float(re.search(r'bootstrap x0 MA01 \S+ \+- (\S+)',ff)[1]),'%.3f'); m('FbootR',r(float(q[2]))*2.3026*float(re.search(r'bootstrap x0 MA01 \S+ \+- (\S+)',ff)[1]),'%.2f'); m('Fgain',float(re.search(r'MA01 -lnL .*fall (\S+)',ff)[1]),'%.0f')
se=open(W+'/first_step.log').read(); q=re.search(r'wall at (\S+), .*seen (\d+) expected (\S+); first',se); m('FxB',float(q[1]),'%.2f'); m('FrB',r(float(q[1])),'%.2f'); m('FrandB',float(q[3]),'%.0f')
eg=open(L1+'/data/results/edgefit0.log').read().split('\n')[0]; q=re.search(r'x0=(\S+) \[(\S+),(\S+)\].*seen (\d+) shuffled (\S+); -0.232..0: (\d+) vs (\S+);',eg); m('Vx',float(q[1]),'%.3f'); m('Vr',r(float(q[1])),'%.2f'); m('Vlo',r(float(q[2])),'%.2f'); m('Vhi',r(float(q[3].rstrip(']'))),'%.2f'); m('Vseen',int(q[4])+int(q[6]),'%d'); m('Vrand',float(q[5])+float(q[7]),'%.0f')
m('Simn',F['sim_n'],'%d'); m('Simf',F['sim_found'],'%d')
for k,i in(('Sa',0),('Sb',1),('Sc',2),('Sd',3),('Se',4),('Sf',5),('Sg',6),('Sh',7)): m(k,100*F['sim_x'][i][3],'%.0f')
for k,i in(('Qa',0),('Qb',1),('Qc',2),('Qd',3),('Qe',4),('Qf',5),('Qg',6)): m(k,100*F['sim_R'][i][3],'%.0f')
m('Simmoved',F['sim_moved'],'%d'); m('Simbelow',F['sim_foundbelow'],'%d'); m('Simspread',F['sim_spread'],'%.3f')
for k,q in(('Db','flag_drop_below'),('Da','flag_drop_above')): m(k,F[q][0],'%d'); m(k+'N',F[q][1],'%d'); m(k+'P',100*F[q][0]/F[q][1],'%.0f')
m('Gn',G['n'],'%d'); 
for k,h in(('Ga','100'),('Gb','1000'),('Gc','10000')):
    for c,f_ in(('M','MA01'),('V','V22')): x,s=G['%s_%s'%(h,f_)][:2]; m(k+c,r(x),'%.2f'); m(k+c+'E',max(.01,r(x)*2.3026*s),'%.2f'); m(k+c+'X',x,'%.3f')
m('GlawC',G['law_10000'][0],'%.1f'); m('Glawe',G['law_10000'][1],'%.2f'); m('Glawi',G['law_10000'][2],'%.1f'); m('Mpow',G['MA01_as_power_0_05'],'%.2f')
e2=open(L1+'/data/results/edge2.log').read(); q={a:(float(b),float(c)) for a,b,c in re.findall(r'^(8 sig[^\n]*?) n \d+ ma (\S+) .*? v22 (\S+) ',e2,re.M)}; m('Vsr',100*(r(q['8 sig strict'][1])-1),'%.0f'); m('Var',100*(r(q['8 sig all quality'][1])-1),'%.0f'); m('Pshort',r(q['8 sig strict Po<1500'][0]),'%.2f')
ed=open(L1+'/data/results/edge.log').read().split('== '); g=lambda t,w:float(re.search(r'^ +%s +gain (\S+)'%w,t,re.M)[1]); par=lambda t,w:[float(v) for v in re.search(r'^ +%s +gain \S+ +par \[([^\]]*)\]'%w,t,re.M)[1].split()]
s_,a_=[t for t in ed if t.startswith('8 sig strict')][0],[t for t in ed if t.startswith('8 sig all')][0]; m('Lconst',g(s_,'ma')-g(s_,'const'),'%.0f'); m('Lfreq',g(s_,'ma')-g(s_,'freq'),'%.0f'); m('Ps',par(s_,'gen')[4],'%.2f'); m('Pa',par(a_,'gen')[4],'%.2f'); m('PsG',g(s_,'gen')-g(s_,'ma'),'%.1f'); m('PaG',g(a_,'gen')-g(a_,'ma'),'%.1f'); m('Vgain',g(s_,'v22')-g(s_,'ma'),'%.1f')
st=open(W+'/ck2_strict.log').read(); q=re.search(r'all n 450 : below -0.05 dex seen (\d+) expected (\S+)',st); m('Swap',float(q[2]),'%.0f'); m('Rulen',int(re.search(r'rule > 0.8 wall\): (\d+)',st)[1]),'%d')
ms=open(W+'/ck2_msc.log').read(); q=re.search(r'outer P<30 yr n (\d+).*?-0.10 (\d+) \((\S+)\), \S+ (\d+) \((\S+)\)',ms); m('Mn',int(q[1]),'%d'); m('Mseen',int(q[2])+int(q[4]),'%d'); m('Mrand',float(q[3])+float(q[5]),'%.0f')
z=N['listed']; y=N['turned']; m('Tlo',z['tilt_draws'][0],'%.0f'); m('Tmed',z['tilt_draws'][1],'%.0f'); m('Thi',z['tilt_draws'][2],'%.0f'); m('Tj',z['tilt_joint'],'%.0f'); m('Cp',z['chi2_positions'],'%.1f'); m('Cq',y['chi2_positions'],'%.1f'); m('Ck',P['free'],'%.1f'); m('Cneed',P['%.1f'%P['i_needed']]-P['free'],'%.0f'); m('Cflat',P['%.1f'%P['i_out']]-P['free'],'%.0f'); m('Ineed',P['i_needed'],'%.0f')
ch=lambda c:(c[1],(c[2]-c[0])/2); a,b=ch(z['change_15feb_1may']); m('Rup',a,'%.1f'); m('RupE',b,'%.1f'); a,b=ch(y['change_15feb_1may']); m('Rdn',-a,'%.1f'); m('RdnE',b,'%.1f'); m('Kup',K['172']['change'],'%.1f'); m('KupE',K['172']['change_sd'],'%.1f'); m('Kdn',-K['116']['change'],'%.1f'); m('KdnE',K['116']['change_sd'],'%.1f'); m('Kout',K['K'][0],'%.1f'); m('Kin',K['K'][1],'%.1f'); m('Gam',z['gamma_joint'],'%.1f')
m('Sr',r(F['star_x']),'%.2f'); m('Srv',r(F['star_xv']),'%.2f'); m('Nnear',F['n_near_all8'],'%d'); m('NnearS',F['n_near_strict'],'%d'); nl=sum(1 for _ in open(OUT+'/impossible_solutions.csv'))-1; m('Nimp',nl,'%d')
rf=[('2833475171682902528','a'),('1989256644804368640','b')]
open(TX+'/numbers.tex','w').write(''.join('\\newcommand{\\%s}{%s}\n'%(k,v) for k,v in M.items())); assert all(re.fullmatch('[A-Za-z]+',k) for k in M); json.dump(M,open(W+'/numbers.json','w'),indent=0)
# predicted velocities
R=[r_ for r_ in csv.DictReader(open(OUT+'/predicted_velocities.csv')) if '2027-02-01'<=r_['date_0h_UT']<='2027-05-10']; mon=dict(zip(('02','03','04','05'),('February','March','April','May'))); pm=lambda v,e:'$%.1f\\pm%.1f$'%(float(v),float(e)); L=[]
for q in R: d=q['date_0h_UT'].split('-'); L.append('%d %s & %s & %s & %s & %s & %s\\\\'%(int(d[2]),mon[d[1]],pm(q['v_tilt172_kms'],q['error_tilt172']),pm(q['v_tilt116_kms'],q['error_tilt116']),q['hours_LaSilla_above30'],q['hours_LaPalma_above20'],q['hours_LaPalma_above25']))
open(TX+'/tab_rv.tex','w').write('\n'.join(L)+'\n')
# near the edge
Q=list(csv.DictReader(open(OUT+'/near_edge.csv'))); L=[]; refit={'2833475171682902528','1989256644804368640','6224937792798662784','1333393663859986944'}
def add(a,b):
    v=[tuple(map(int,x.split('/'))) for x in(a,b) if x]; return '%d/%d'%(sum(x[0] for x in v),sum(x[1] for x in v)) if v else ''
for q in Q:
    f1=lambda k,d:('%.'+str(d)+'f')%float(q[k]); no=''.join((('d' if q['strict_flag']=='0' else ''),('r' if q['source_id'] in refit else ''),('x' if q['note'] else ''),('b' if q['source_id']=='5631957531114701056' else ''))); iv=('$%.2f\\pm%.2f$'%(float(q['inner_velocity_factor']),float(q['inner_velocity_factor_error']))) if q['inner_velocity_factor'] else ''
    pi=float(q['P_in_d']); L.append(' & '.join((q['source_id'],f1('G',1),'%.2f'%pi if pi<100 else '%.1f'%pi,f1('P_out_d',1),f1('e_out',2),'$%.2f\\pm%.2f$'%(float(q['ratio_over_MA01']),float(q['ratio_over_MA01_error'])),'%.0f, %.0f'%(float(q['tilt_A_deg']),float(q['tilt_B_deg'])),iv,q['velocity_tilt'],add(q['kept_first_tilt_A'],q['kept_second_tilt_A']),add(q['kept_first_tilt_B'],q['kept_second_tilt_B']),no))+'\\\\')
open(TX+'/tab_near.tex','w').write('\n'.join(L)+'\n'); print(len(M),'numbers'); print({k:M[k] for k in M})
