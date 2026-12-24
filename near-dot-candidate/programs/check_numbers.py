"""Compares the numbers printed in the paper with the tables. Needs only Python 3 itself.   python programs/check_numbers.py"""
import os,re,csv,json,hashlib,sys,math
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0,'programs/check'); import colours as K
rd=lambda p:open(p,encoding='utf-8').read(); T=re.sub(r'\s+',' ',rd('tex/paper.tex')); tab=lambda n:list(csv.DictReader(open('tables/'+n+'.csv',encoding='utf-8'))); bad=n=0
def ck(text,*pairs):
    "text must stand in the paper; each pair: number as printed, value from the tables"
    global bad,n
    if text not in T: bad+=1; print('NOT IN THE TEXT:',text)
    for s,v in pairs:
        n+=1; k=len(s.split('.')[1]) if '.' in s else 0
        if abs(float(v)-float(s))>.5001*10**-k or s.lstrip('+-') not in text.replace(',',''): bad+=1; print('DIFFERS: "%s" in "%s", tables say %.5g'%(s,text[:80],float(v)))
def yes(what,x):
    global bad,n
    n+=1
    if not x: bad+=1; print('FALSE:',what)
A,B='1920925845419783680','4769814791437820416'
# ---- the search
L=list(csv.DictReader(open('data/list_456.csv'))); S={r['gaia_dr4']:r for r in tab('search_341_objects')}; H=tab('strong_halpha_114'); h={r['gaia_dr4']:r for r in H}; f=lambda x: float(x) if x else float('nan')
ck('There are 456',('456',len(L))); ck('Among 341 objects of this kind',('341',len(S))); yes('limits of the list',all(4.6<=float(r['zq'])<=6.3 and float(r['gm'])<20.2 and .9<=float(r['bp_rp'])<=2.4 and abs(float(r['b']))>8 for r in L))
ext=[r for r in L if f(r['gm'])-f(r['rpm'])-(.02+.6*f(r['bp_rp']))<=.45]; ck('the red spectra of the 341 compact objects',('341',len(S))); yes('compact ones are the 341',{r['source_id'] for r in ext}==set(S))
line=[r for r in S.values() if r['result'] not in('no strong line','weak line','line with a step, as in true far quasars')]; ck('Of these, 180 have a strong line',('180',len(line)))
ck('138 blue spectra, 130 of them for the 180',('138',sum(bool(r['blue_light']) for r in S.values())),('130',sum(bool(r['blue_light']) for r in line)))
ck('left 114.',('114',len(H))); yes('114 in both tables',set(h)=={r['gaia_dr4'] for r in S.values() if r['result'].startswith('strong line') and 'not read' not in r['result']})
Z={'J1025':'3887237082699390080','J1022':'3875607960529510272','J1717':'1340670712848310912'}; q={r['source_id']:r for r in L}; ck('have Gaia redshifts of 4.89, 5.54 and 5.40',('4.89',q[Z['J1025']]['zq']),('5.54',q[Z['J1022']]['zq']),('5.40',q[Z['J1717']]['zq'])); ck('at redshift 5.51.',('5.51',q[A]['zq'])); ck('Gaia redshift 5.36',('5.36',q[B]['zq'])); yes('known dots among the 114',set(Z.values())<=set(h))
ck('($G=19.96$, $z=0.2149$)',('19.96',q[A]['gm'])); ck('($G=19.92$)',('19.92',q[B]['gm']))
v=[r for r in H if r['verdict_from_sharp_spectrum'] and r['public_spectra']]; yes('thirteen with sharp spectra',len(v)==13); yes('nine reddened',sum(r['verdict_from_sharp_spectrum'].startswith('reddened') for r in v)==9); yes('three known dots',sum(r['verdict_from_sharp_spectrum'].startswith('known dot') for r in v)==3)
C=tab('redshift_check'); ck('40 objects have a printed redshift. For 35 it agrees',('40',len(C)),('35',sum(r['agrees_within_0.02']=='yes' for r in C)))
key,ver=json.load(open('tables/blind_key.json')),json.load(open('tables/blind_verdicts.json')); yes('30 controls in the blind look',sum(w=='control' for s,w in key.values())==30)
co=[json.loads(l) for l in __import__('gzip').open('data/gaia_coefficients.jsonl.gz','rt')]; ck('tuned on 89 known objects',('89',sum(r['set']!='searched' for r in co))); yes('341 searched',sum(r['set']=='searched' for r in co)==341)
m=[r for r in H if f(r['W2_W3'])>=3.35 and not r['gaia_variability_class']]; yes('six with both marks',{r['gaia_dr4'] for r in m}=={A,B,Z['J1022'],Z['J1717'],'1058138486987574784','793552691778707584'}); yes('ranks',h[A]['rank_frozen_rule']=='3' and h[B]['rank_frozen_rule']=='1')
w=tab('w2w3_known_objects'); a=[r for r in w if r['group'].startswith('infrared')]; ck('25 of 150 infrared-red Seyferts',('25',sum(f(r['W2_W3'])>=3.35 for r in a)),('150',len(a))); d=[r for r in w if r['group']=='near dot in a paper' and f(r['W3_signal_to_noise'])>=5]; yes('six of ten dots',len(d)==10 and sum(f(r['W2_W3'])>=3.35 for r in d)==6)
# ---- J2348+4012, the line
F=json.load(open('tables/fits_halpha.json')); g=lambda mk,s,k:[r for r in F if r['masked']==mk and r['shape']==s and r['kind']==k][0]
ck('$\\chi^2=1377$ without absorption and 903 with it, for 640 pixels',('1377',g('with','GG','none')['chi2']),('903',g('with','GG','abs')['chi2']),('640',g('with','GG','abs')['n'])); ck('the values are 1164 and 772',('1164',g('without','GG','none')['chi2']),('772',g('without','GG','abs')['chi2'])); ck('763 against 1026',('763',g('nosky','GG','abs')['chi2']),('1026',g('nosky','GG','none')['chi2'])); ck('uncertain by 130\\kms',('130',round(g('nosky','GG','abs')['ev'],-1)))
ab=[r for r in F if r['kind']=='abs' and r['masked']!='nosky']; yes('width 1000 to 2000 km/s',min(r['fwhm'] for r in ab)>=990 and max(r['fwhm'] for r in ab)<=2010); yes('dip at 280 to 350 km/s, rounded',round(min(-r['vabs'] for r in ab),-1)>=270 and max(-r['vabs'] for r in ab)<=350); yes('about 10 A',all(8.4<r['EWabs_A']<10.7 for r in ab)); e=[x for r in F if r['kind']=='abs' and r['masked']=='with' for x in r['EW_Ha']]; ck('or 410 to 790\\,\\AA\\ over all shapes',('410',round(min(e),-1)),('790',round(max(e),-1)))
sk=rd('logs/check_skytest.log'); ck('instead of absorption gives 1118',('1118',re.search(r'with GG chi2: none \d+, sky residual (\d+)',sk)[1])); r=[abs(float(x)) for x in re.findall(r'np\.float64\((-?[\d.]+)\)',sk.split('\n')[1])]; ck('7 to 12 times the scatter',('7',min(r)),('12',max(r)))
mo=[l for l in rd('logs/check_more.log').split('\n') if l.startswith('GG')]; lim=[float(re.search(r'2s lower limit ([\d.]+)',l)[1]) for l in mo]; ck('at least 13, 7 and 6',('13',lim[0]),('7',lim[1]),('6',lim[2])); x=[tuple(map(float,re.search(r'narrow (-?[\d.]+)\+-([\d.]+)',l).groups())) for l in mo]; W=sum(1/s**2 for _,s in x); yes('[N II] below 0.05',sum(a/s**2 for a,s in x)/W+2/W**.5<.05)
ha=json.load(open('data/lamost_headers.json')); yes('dates and fibre',[ha[o]['DATE-OBS'][:10] for o in('476515065','483315065','483415065')]==['2016-11-04','2016-11-23','2016-11-23'] and len({ha[o]['FIBERID'] for o in('476515065','483315065','483415065')})==1)
ck('586\\,\\AA\\ at the source',('586',h[A]['rest_width_A']))
# ---- colours and changes
P=K.P; W_='II/328/allwise'; ck('$W1-W2=1.32$ and $W2-W3=3.84$',('1.32',P['A',W_,'W1mag']-P['A',W_,'W2mag']),('3.84',P['A',W_,'W2mag']-P['A',W_,'W3mag']))
X1,_,c1=K.visits('w1mpro','w1sigmpro'); X2,_,c2=K.visits('w2mpro','w2sigmpro'); ck('In 22 visits of NEOWISE over 10.5 years it is constant ($\\chi^2=28$ in $W1$ and 13 in $W2$ for 21 degrees',('22',len(X1)),('10.5',(X1[-1][0]-X1[0][0])/365.25),('28',c1),('13',c2),('21',len(X2)-1))
z=[r for r in csv.DictReader(open('data/ztf_A.csv')) if r['good_pictures']=='823'][0]; ck('in 823 ZTF pictures',('823',z['good_pictures'])); yes('variation under about 0.05 mag',(float(z['rms_mag'])**2-float(z['median_error_mag'])**2)**.5<.055)
sa,sb,sc=K.uvslope('A'),K.uvslope('J1022'),K.uvslope('J1025'); ck('$+0.3\\pm0.8$',('0.3',sa[0]),('0.8',sa[1])); ck('$-1.0\\pm0.5$ and J1025 $+0.7\\pm0.4$',('-1.0',sb[0]),('0.5',sb[1]),('0.7',sc[0]),('0.4',sc[1])); ck('between 291 and 393\\,nm',('291',354/1.2149),('393',477/1.2149))
b=rd('logs/check_colours.log'); ck('a scatter of only 0.13\\,mag, and by no more than 0.32\\,mag',('0.13',re.search(r'band ([\d.]+) mag',b)[1]),('0.32',re.search(r'up to ([\d.]+)',b)[1])); ck('$J-K$ is 1.41 and 1.43',('1.41',P['B',K.VH,'Jap3']-P['B',K.VH,'Ksap3']),('1.43',P['J1022',K.UK,'Jmag1']-P['J1022',K.UK,'Kmag'])); ck('($z-Y=0.14$)',('0.14',P['B',K.DE,'zmagPSF']-P['B',K.DE,'YmagPSF']))
ck('is 1430\\,\\AA; Gaia gives 1515\\,\\AA',('1430',round(f(h[B]['rest_width_A']),-1)),('1515',h[Z['J1022']]['rest_width_A'])); ck('$g=21.6$, $r=20.1$, $i=19.0$',('21.6',P['A',K.PS,'gmag']),('20.1',P['A',K.PS,'rmag']),('19.0',P['A',K.PS,'imag'])); ck('$g=21.3$, $r=20.0$, $i=18.9$',('21.3',P['B',K.DE,'gmagPSF']),('20.0',P['B',K.DE,'rmagPSF']),('18.9',P['B',K.DE,'imagPSF']))
def hms(a,d): a/=15; s=abs(d); return '%02d:%02d:%05.2f'%(a,a%1*60,round((a*60)%1*60,2)),'%02d:%02d:%04.1f'%(s,s%1*60,round((s*60)%1*60,1))
for s,t in((A,'23:48:44.93 +40:12:10.2'),(B,'05:17:01.67 $-$55:12:28.7')): x=hms(float(q[s]['ra']),float(q[s]['dec'])); yes('place '+t,x[0] in t and x[1] in t and t in T)
# ---- the frozen rule: hash of the text above the first addendum, and of the text with one and with two addenda
R=rd('rules/RULE.md'); hs=[l.split()[0] for l in rd('rules/RULE.sha256').split('\n') if l.strip().endswith('RULE.md')]; cut=[R[:R.index('\n## Addendum, 24')],R[:R.index('\n## Addendum 2')],R]; yes('three hashes of the rule',all(any(hashlib.sha256((c+t).encode()).hexdigest()==h_ for t in('','\n')) for c,h_ in zip(cut,hs)))
print('RESULT numbers checked',n,'problems',bad)
