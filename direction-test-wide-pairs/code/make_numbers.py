"""numbers.tex for the paper, every value from the files in out/"""
import json,sys,re
from direction import *
R=json.load(open(os.path.join(O,'result.json')));S=json.load(open(os.path.join(O,'second.json')));R1=json.load(open(os.path.join(O,'result_v1.json')));V1=dict(R1['main'],N=R1['N']);S1=json.load(open(os.path.join(O,'second_v1.json')));BI=json.load(open(os.path.join(O,'binaries.json')));X={}
pc_=lambda v:'%.1f'%(100*v)
num=lambda v:'{:,}'.format(int(v)).replace(',','\\,')
f=lambda v,n=2:('$%+.'+str(n)+'f$')%v if abs(round(v,n))>0 else '$0.'+'0'*n+'$'
pm=lambda v,n=2:('$%+.'+str(n)+'f\\pm%.'+str(n)+'f$')%(v[0]+0.,v[1]) if round(v[0],n)!=0 else ('$0.'+'0'*n+'\\pm%.'+str(n)+'f$')%v[1]
s1=lambda v:'%.1f'%abs(v)
def put(k,v): X[k]=re.sub(r'^\$(.*)\$$',r'\\ensuremath{\1}',str(v))
def block(pre,o):
    for a,b in (('nopole','N'),('pole','P')):
        for c,d in (('speed','s'),('direction','d'),('both','b')): v=o[a+'_'+c];put(pre+b+d,pm(v));put(pre+b+d+'Q',s1(v[3]));put(pre+b+d+'N',s1(v[2]))
for p,o in (('M',R['main']),('O',R['old']),('T',R['oldT_newcal']),('V',R['draws']),('J',R['jack']),('C',R['control']),('K',R['close']),('L',R['controls_joined']),('S',S),('Y',V1),('Z',R['no_neighbour_cut']),('B',R['removed']),('H',R['share']),('U',S1)): block(p,o)
put('N','{:,}'.format(R['N']).replace(',','\\,'));put('NY',num(R1['N']));put('NZ',num(R['no_neighbour_cut']['N']));put('NB',num(R['removed']['N']));put('NS',num(S['N']));put('NU',num(S1['N']));put('NBp','%.1f'%(100*R['removed']['N']/R1['N']));put('shL','%.0f'%(100*R['share']['left']));put('shA','%.0f'%(100*R['share']['speeds']['v1'][0]));put('shB','%.0f'%(100*R['share']['speeds']['v2'][0]))
ST=json.load(open(os.path.join(O,'second_on_table.json')));put('secC',pm(ST['control'][1:3]));put('secK',pm(ST['close'][3:5]));put('askT',num(BI['asked_by_table']));put('askA',num(BI['stars']));bp=BI['pairs']['0'];put('taA',pc_(R['share']['speeds']['v1'][1]));put('taB',pc_(R['share']['speeds']['v2'][1]))
for k_,v_ in zip('abcd',R['share']['tail_mock']): put('ta'+k_,pc_(v_))
put('biA',num(bp['bit1']));put('biS',num(bp['bit2']));put('biE',num(bp['bit4']));put('biK',num(BI['pairs']['1']['binary']));put('biC',num(BI['pairs']['2']['binary']))
v1=json.load(open(os.path.join(O,'result_v1.json')))
for p,q in (('Q','draws'),('G','jack'),('C','control')): block('Y'+p,v1[q])
for c,l in (('N','nopole_both'),('P','pole_both')): put('ynor'+c,pm(v1['splits']['north'][l]));put('ysou'+c,pm(v1['splits']['south'][l]));put('shift'+c,'%.2f'%(R['main'][l][0]-v1['main'][l][0]));put('shiftS'+c,'%.1f'%(abs(R['main'][l][0]-v1['main'][l][0])/v1['main'][l][1]))
z=R['neighbour'];pc=lambda v:'%.1f'%(100*v);put('nbR',num(z['removed']));put('nbO',num(z['of']));put('nbLo',pc(min(v[0] for v in z['angle'])));put('nbHi',pc(max(v[0] for v in z['angle'])));put('nbE',pc(max(v[1] for v in z['angle'])));put('nbUl','%.0f'%(100*min(v[0] for v in z['u'])));put('nbUh','%.0f'%(100*max(v[0] for v in z['u'])));put('nbPl','%.0f'%(100*z['latitude'][0][0]));put('nbPh',pc(z['latitude'][-1][0]))
put('NC','{:,}'.format(R['control']['N']).replace(',','\\,'));put('NK','{:,}'.format(R['close']['N']).replace(',','\\,'));put('NL','{:,}'.format(R['controls_joined']['N']).replace(',','\\,'))
c=R['cal'];e=R['cal_err'];put('calS','%.2f'%c[0]);put('calD','%.2f'%c[1]);put('calSp','%.2f'%c[2]);put('calDp','%.2f'%c[3]);put('calE','%.2f'%max(e[:4]));put('nwS',pm([R['newton_mock'][0][0],R['newton_mock'][1][0]],3));put('nwD',pm([R['newton_mock'][0][1],R['newton_mock'][1][1]],3));put('nwSp',pm([R['newton_mock'][0][2],R['newton_mock'][1][2]],3));put('nwDp',pm([R['newton_mock'][0][3],R['newton_mock'][1][3]],3))
sc=R['mock_scatter'];put('scatS','%.2f'%(sc[0]/c[0]));put('scatD','%.2f'%(sc[1]/c[1]))
put('chiN','%.1f'%R['chi2']['newton'][0]);put('pN','%.2f'%R['chi2']['newton'][1]);put('chiQ','%.1f'%R['chi2']['qumond'][0]);put('pQ','%.0e'%R['chi2']['qumond'][1])
put('pQ','%.3f'%R['chi2']['qumond'][1]);dc=R['chi2']['qumond'][0]-R['chi2']['newton'][0];put('dchi','%.1f'%dc);put('odds','%.0f'%np.exp(dc/2))
put('poleS',pm(R['pole_term'][:2]));put('poleD',pm(R['pole_term'][2:]));put('poleSs',s1(R['pole_term'][0]/R['pole_term'][1]));put('poleC',pm(R['control']['pole']));put('poleK',pm(R['close']['pole']))
Ch=R['choices'];fair=[k for k in Ch if k.split('_')[0] in ('main','su','qu','turn') and not k.startswith('two')];tb=[k for k in Ch if k.startswith('two') or k.startswith('simple')]
for p,ks in (('F',fair),('G',fair+tb)):
    for a,b in (('nopole','N'),('pole','P')):
        q=[Ch[k][a+'_both'][3] for k in ks];v=[Ch[k][a+'_both'][0] for k in ks];put(p+b+'lo','%.1f'%min(q));put(p+b+'hi','%.1f'%max(q));put(p+b+'vlo',f(min(v)));put(p+b+'vhi',f(max(v)))
dr=[Ch[k]['nopole_direction'][3] for k in fair];put('Dlo','%.1f'%min(dr));put('Dhi','%.1f'%max(dr));dr=[Ch[k]['nopole_speed'][3] for k in fair];put('Slo','%.1f'%min(dr));put('Shi','%.1f'%max(dr))
D=R['D'];put('Dv',pm(D[:2],3));put('Dn','{:,}'.format(D[2]).replace(',','\\,'));put('Dq',f(D[3],3));put('Dnw',f(D[4],3))
h=R['shape'];put('hZ',pm(h['pole_wide10'],3));put('hZs',s1(h['pole_wide10'][0]/h['pole_wide10'][1]));put('hZn','{:,}'.format(h['pole_wide10'][2]).replace(',','\\,'));put('hZa',pm(h['pole_wide'],3));put('hZc',pm(h['pole_control'],3));put('hX',pm(h['field_wide'],3))
dw=R['draws'];put('drS','%.2f'%(dw['scatter'][0]/c[0]));put('drD','%.2f'%(dw['scatter'][1]/c[1]))
T,To=template('main'),template('old')
for n,u in (('a',1.02),('b',1.6),('c',2.3),('d',4.4),('e',9.)):
    put('do'+n,'%.3f'%To.d(np.array([u]))[0]);put('dn'+n,'%.3f'%T.d(np.array([u]))[0]);put('eo'+n,'$%.3f$'%To.e(np.array([u]))[0]);put('en'+n,'$%.3f$'%T.e(np.array([u]))[0])
put('medS','{:,.0f}'.format(R['sample']['s'][1]).replace(',','\\,'));put('loS','{:,.0f}'.format(round(R['sample']['s'][0],-2)).replace(',','\\,'));put('hiS','{:,.0f}'.format(round(R['sample']['s'][2],-2)).replace(',','\\,'));put('medD','%.0f'%R['sample']['D']);put('nT','{:,}'.format(sum(R['sample']['u'][4:])+R['sample']['u'][3]).replace(',','\\,'));put('nTh','{:,}'.format(sum(R['sample']['u'][5:])).replace(',','\\,'))
z=R['axes'];put('axS','%.2f'%z['rms_speed']);put('axD','%.2f'%z['rms_direction']);put('axQ','%.1f'%z['nopole_both'][3]);put('axA',pm(z['nopole_both']));put('axQp','%.1f'%z['pole_both'][3])
g=lambda a,b:abs(a[0]-b[0])/np.hypot(a[1],b[1])
for c,l in (('N','nopole_both'),('P','pole_both')): a,b=R['splits']['north'][l],R['splits']['south'][l];put('nor'+c,pm(a));put('sou'+c,pm(b));put('ns'+c,'%.1f'%g(a,b))
put('Dsig','%.1f'%((D[0]-D[4])/D[1]));put('DsigQ','%.1f'%(abs(D[0]-D[3])/D[1]))
T3=json.load(open(os.path.join(O,'second_template.json')))
for q in 'de': put('rt'+q,'$%.2f\\pm%.2f$'%tuple(T3['ratio_'+q][2:4]))
for q in 'de': put('ro'+q,'$%.2f\\pm%.2f$'%tuple(T3['ratio_'+q+'_odd'][2:4]));put('rb'+q,'%.2f'%min(T3['ratio_'+q][0]));put('rx'+q,'%.0f'%(100*max(abs(1-x) for x in T3['ratio_'+q][0])))
put('secRuns',T3['runs']);put('runs',len(glob.glob(os.path.join(O,'sim_main_[0-9]*.npz'))));put('nullmax','%.1f'%max(abs(a/e) for v in R['null'].values() for a,e in zip(*v)))
fl=json.load(open(os.path.join(O,'redraw.json')));X.update({k:'{:,}'.format(v).replace(',','\\,') for k,v in dict(fUse=fl['usable'],fBoth=fl['both'],fRuwe=fl['flow'][1][1],fNss=fl['flow'][2][1],fEmp=BI['empty_ruwe_wide'],fAll=BI['wide_downloaded'],fNb=BI['pairs']['3']['pairs'],fIpd=fl['flow'][3][1],fPlx=fl['flow'][4][1]).items()})
for k,p in (('W','two_q1'),('X','two_q05')): v=Ch[p+'_0.25'];put(k+'cal','%.2f'%v['cal'][0]);put(k+'cald','%.2f'%v['cal'][1]);put(k+'Nb',pm(v['nopole_both']));put(k+'NbQ',s1(v['nopole_both'][3]));put(k+'Pb',pm(v['pole_both']));put(k+'PbQ',s1(v['pole_both'][3]))
put('errOd','%.2f'%R['old']['nopole_direction'][1]);put('errMd','%.2f'%R['main']['nopole_direction'][1])
rows=[]
lab=dict(main='thermal births',su='births with $f(e)\\propto e^{1.5}$',qu='no extra speed at birth',turn='field turns once in 220 Myr',fl='flat eccentricities',mix='fully mixed orbits',simple='``simple\'\' function',two_q1='two-body force, equal masses',two_q05='two-body force, masses 2:1')
for k,v in Ch.items():
    p,h=k.rsplit('_',1);cc=v['cal']
    if p=='simple': rows.append('\\midrule')
    rows.append('%s & %.0f & %.2f & %s & %s & %s & %s & %s\\\\'%(lab[p],100*float(h),cc[0],'%.2f'%cc[1] if abs(cc[1])>.15 else '--',pm(v['nopole_both']),s1(v['nopole_both'][3]),pm(v['pole_both']),s1(v['pole_both'][3])))
open(os.path.join(H,'..','paper','tab_choices.tex'),'w').write('\n'.join(rows)+'\n')
q=R['populations'];put('flat',f(q['flat']));put('psi',pm([q['cos2psi'],q['cos2psi_err']],3));put('hmix',f(q['h_mix']));put('hmain',f(q['h_main']))
rows=[];nl={'u 0.5-1.4':'$u$ from 0.5 to 1.4','u 1.4-3':'$u$ from 1.4 to 3','u above 3':'$u$ above 3','latitude above 30':'latitude above 30$^\\circ$','latitude below 30':'latitude below 30$^\\circ$','error below 0.2':'velocity error below 0.2\\,$v_{\\rm N}$','farther':'farther than 350 pc','north':'north of the Galactic plane','south':'south of the Galactic plane'}
for k,v in R['splits'].items(): rows.append('%s & %s & %s & %s\\\\'%(nl.get(k,k),'{:,}'.format(v['N']).replace(',','\\,'),pm(v['nopole_both']),pm(v['pole_both'])))
open(os.path.join(H,'..','paper','tab_splits.tex'),'w').write('\n'.join(rows)+'\n')
open(os.path.join(H,'..','paper','numbers.tex'),'w').write('% made by make_numbers.py from out/result.json, out/second.json and the template tables\n'+'\n'.join('\\expandafter\\def\\csname n:%s\\endcsname{%s}'%kv for kv in X.items())+'\n');json.dump(X,open(os.path.join(O,'numbers.json'),'w'),indent=1);print(len(X),'numbers written')
