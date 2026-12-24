"""Checks the numbers of the paper against the tables, and computes the main ones again from the stars.
Needs only Python 3 itself.   python programs/check_numbers.py"""
import os,re,csv,json,math,hashlib
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); rd=lambda p:open(p,encoding='utf-8').read(); T=re.sub(r'\s+',' ',rd('tex/paper.tex')); C=lambda p:list(csv.DictReader(open('tables/'+p,encoding='utf-8'))); bad=n=0
def ck(text,*pairs):
    "text must stand in the paper; each pair is (number as printed, value from the files)"
    global bad,n
    if text not in T: bad+=1; print('NOT IN THE TEXT:',text)
    for s,v in pairs:
        n+=1; v=float(v); s0=s.replace(',',''); k=len(s0.split('.')[1]) if '.' in s0 else 0
        if abs(v-float(s0))>.5000001*10**-k or s.lstrip('+-') not in text: bad+=1; print('DIFFERS: "%s" in "%s", files say %.5g'%(s,text[:70],v))
def about(text,s,v,tol):
    "a rounded or estimated number: printed value within tol of the files"
    global bad,n
    n+=1
    if text not in T or abs(v-float(s))>tol: bad+=1; print('DIFFERS (rounded):',s,'in',text[:70],'files say %.4g'%v)
def yes(what,x):
    global bad,n
    n+=1
    if not x: bad+=1; print('FALSE:',what)
# ---------- 1. the motion of the spur once more, from the 989 stars and the 3,393 unrelated ones: one common motion plus a smooth background (own search, no library)
S=C('spur_box_all_stars.csv'); B=[(float(r['along']),float(r['across'])) for r in C('off_stream_stars.csv')]; M={r['what']:r for r in C('motion.csv')}
near=[r for r in S if abs(float(r['along']))<1.2 and abs(float(r['across']))<.7]; h=.3
bg=[sum(math.exp(-.5*((float(r['along'])-x)**2+(float(r['across'])-y)**2)/h**2) for x,y in B if abs(x)<2.8 and abs(y)<2.3)/len(B)/2/math.pi/h**2 for r in near]; N=len(S)
Q=[(float(r['along']),float(r['across']),float(r['along_err'])**2,float(r['across_err'])**2,float(r['cov'])) for r in near]
def lnl(a,b,s1,s2,f):   # stars outside the window only feel the background
    t=(N-len(near))*math.log(1-f)
    for (x,y,u,v,c),g in zip(Q,bg):
        A,D=u+s1*s1,v+s2*s2; d=A*D-c*c; p,q=x-a,y-b; t+=math.log(f*math.exp(-.5*(D*p*p-2*c*p*q+A*q*q)/d)/2/math.pi/math.sqrt(d)+(1-f)*g)
    return t-.5*(math.log(s1/.08)/.7)**2-.5*(math.log(s2/.04)/.7)**2
p=[0.,0.,.08,.03,.06]; st=[.04,.04,.03,.01,.02]; best=lnl(*p)
while max(st)>5e-4:
    moved=False
    for i in range(5):
        for sg in(1,-1):
            q=list(p); q[i]+=sg*st[i]
            if q[2]>.003 and q[3]>.003 and 0<q[4]<1:
                v=lnl(*q)
                if v>best+1e-9: p,best,moved=q,v,True; break
    if not moved: st=[x/2 for x in st]
m=M['spur']; print('from the stars alone: along %+.3f, across %+.3f, stars with one motion %.1f'%(p[0],p[1],p[4]*N)); yes('main result from the stars',abs(p[0]-float(m['along']))<.004 and abs(p[1]-float(m['across']))<.004 and abs(p[4]*N-float(m['with_common_motion']))<1.5)
# ---------- 2. text against files
ck('the difference is $-0.035\\pm0.016$ ($\\pm0.015$) \\masyr\\ along the stream and $+0.001\\pm0.009$ ($\\pm0.015$) \\masyr\\ across it',('-0.035',m['along']),('0.016',m['along_err']),('+0.001',m['across']),('0.009',m['across_err']))
ck('It contains 989 stars.',('989',len(S))); ck('from 3,393 stars farther away',('3,393',len(B))); ck('About 61 stars share one motion',('61',m['with_common_motion']))
km=lambda x:x*4.7405*7.8; e1,e2=math.hypot(float(m['along_err']),.015),math.hypot(float(m['across_err']),.015); ck('or $-1.3\\pm0.8$ and $0.0\\pm0.6$\\kms\\ with both errors combined',('-1.3',km(float(m['along']))),('0.8',km(e1)),('0.0',km(float(m['across']))),('0.6',km(e2))); ck('(0.1\\masyr\\ is 3.7\\kms)',('3.7',km(.1)))
ck('35 stars in a cell where 0.4 are expected',('35',sum(abs(float(r['along']))<.125 and abs(float(r['across']))<.125 for r in S)))
g3=M['piece 3']; ck('we find $+0.002\\pm0.022$ ($\\pm0.015$)',('+0.002',g3['across']),('0.022',g3['across_err'])); br=M['bright G<19.3']; ck('that of the brighter stars, is 2.4 sigma',('2.4',abs(float(br['along']))/math.hypot(float(br['along_err']),.015))); yes('no piece beyond two sigma',all(abs(float(M[k][a]))<2*math.hypot(float(M[k][a+'_err']),.015) for k in('piece 1','piece 2','piece 3') for a in('along','across')))
P={}
for r in C('printed_curves_2019_fig4.csv'): P.setdefault(r['model'],[]).append((float(r['phi1']),float(r['along']),float(r['across'])))
def at(k,x,j):
    for a,b in zip(P[k],P[k][1:]):
        if a[0]<=x<=b[0]: return a[j]+(b[j]-a[j])*(x-a[0])/(b[0]-a[0])
ck('Model A has offsets of $+0.46$\\masyr\\ along and $+0.08$ across at $\\phi_1=-33^\\circ$; B has $+0.33$ and $+0.08$, C has $+0.49$ and $+0.12$',*[(s,at(k,-33.,j)) for k,j,s in(('A',1,'+0.46'),('A',2,'+0.08'),('B',1,'+0.33'),('B',2,'+0.08'),('C',1,'+0.49'),('C',2,'+0.12'))])
log=rd('programs/second_run/data/m2_open.log'); g=lambda k:re.search(r'printed kick '+k+r'.*?along ([+-][\d.]+) \+- ([\d.]+)',log).groups(); a,b,c=g('A'),g('B'),g('C')
ck('For the main model we get $-0.09\\pm0.04$; for B and C $-0.08\\pm0.05$ and $-0.04\\pm0.03$',('-0.09',a[0]),('0.04',a[1]),('-0.08',b[0]),('0.05',b[1]),('-0.04',c[0]),('0.03',c[1]))
u=re.search(r'no polynomial: along ([+-][\d.]+) \+- ([\d.]+) across ([+-][\d.]+) \+- ([\d.]+)',log).groups(); ck('we get $-0.025\\pm0.015$ and $+0.001\\pm0.010$',*zip(('-0.025','0.015','+0.001','0.010'),u)); ck('comes from 648 stars on the stream',('648',re.search(r'track from (\d+) stars',log).group(1)))
J=json.load(open('tables/flyby_summary.json')); O,V=J['log19'],J['modern']; RUN=C('flyby_runs.csv'); Y=C('flybys.csv')
rows=[l for l in rd('tex/paper.tex').split('\\midrule\n')[1].split('\\bottomrule')[0].strip().split('\\\\\n') if l.strip()]; yes('six rows in Table 1',len(rows)==6)
for l,r in zip(rows,(M[k] for k in('spur','piece 1','piece 2','piece 3','bright G<19.3','faint G>=19.3'))):
    z=[float(x) for x in re.findall(r'(?<![\d.<\w=-])[+-]?\d+(?:\.\d+)?',re.sub(r'\\hbox\{.*?\}|\\pm',' ',l.split('&',1)[1]).replace('$',' '))]; v=[float(r[k]) for k in 'with_common_motion along along_err across across_err check_with_common_motion check_along check_along_err check_across check_across_err'.split()]
    yes('Table 1, '+r['what'],len(z)==10 and all(abs(x-y)<=(.5001 if i in(0,5) else .00051) for i,(x,y) in enumerate(zip(z,v))))
q=lambda g,k:J[g][k]
ck('In the Galaxy of 2019, 1.4 per cent of the family agree, and the four runs give 0.8 to 2.5 per cent.',('1.4',100*O['share']),('0.8',100*O['lo']),('2.5',100*O['hi'])); ck('it is 2.7 per cent (1.3 to 5.5) and at most 0.2 per cent',('2.7',100*q('log19_v','share')),('1.3',100*q('log19_v','lo')),('5.5',100*q('log19_v','hi')),('0.2',100*q('modern_v','hi'))); yes('modern share below 0.1 per cent in every run','below 0.1 per cent in every run' in T and V['hi']<.001 and all(float(r['share_agree'])<.001 for r in RUN if r['galaxy']=='modern'))
yes('640,000 draws, four runs each',len(RUN)==8 and all(r['draws']=='640000' for r in RUN)); yes('not converged by the rule',min(float(r['effective']) for r in RUN)<100)
ck('spur minus stream is $-26\\pm17$\\,pc',('-26',O['d']),('17',O['e'])); ck('Spur minus stream is $-26\\pm17$\\,pc with the Galaxy of 2019 and $-40\\pm30$\\,pc with a modern one',('-26',O['d']),('17',O['e']),('-40',V['d']),('30',V['e']))
ck('$+0.171$\\masyr\\ per 100\\,pc, with a scatter of 0.033',('+0.171',O['slope']),('0.033',O['scatter'])); about('about 160\\,pc out of the plane','160',O['geo0'][0],8); about('only about 40\\,pc farther out within that plane','40',O['geo0'][1],8); about('some 290\\,pc farther out and 50\\,pc out of the plane','290',O['geo1'][1],8); about('some 290\\,pc farther out and 50\\,pc out of the plane','50',O['geo1'][0],8)
about('210 to 670\\,pc behind the stream','210',O['dist'][1],6); about('210 to 670\\,pc behind the stream','670',O['dist'][3],6); about('510 to 1060\\,pc in the modern one','510',V['dist'][1],6); about('510 to 1060\\,pc in the modern one','1060',V['dist'][3],6); ck('With the recent, heavy flybys it is $+0.61$ and $+1.21$',('+0.61',O['along'][2]),('+1.21',V['along'][2]))
K={(r['galaxy'],r['part'],r['radial_velocity_offset'][:3]):{k:float(v) for k,v in r.items() if k not in('galaxy','part','radial_velocity_offset') and v!='nan'} for r in C('flyby_parts.csv')}; old,new,rng='older than 0.25 Gyr','younger than 0.25 Gyr','inside the ranges of 2019'; L,W='log19','modern'
ck('is $+0.51$\\masyr\\ in the old Galaxy and $+0.37$ in the modern one',('+0.51',K[L,old,'any']['along50']),('+0.37',K[W,old,'any']['along50']))
ck('the share in the Galaxy of 2019 is 2.1 per cent (0.8 to 4.3), and 3.6 (1.7 to 6.5) with the radial velocity unchanged',*[(s,100*K[L,rng,v][k]) for s,v,k in(('2.1','any','share_agree'),('0.8','any','share_agree_lowest_run'),('4.3','any','share_agree_highest_run'),('3.6','bel','share_agree'),('1.7','bel','share_agree_lowest_run'),('6.5','bel','share_agree_highest_run'))])
ck('In ours, 37 per cent of the weight (98 per cent in the modern Galaxy) lies in flybys less than 0.25 billion years ago',('37',100*K[L,new,'any']['share_of_weight']),('98',100*K[W,new,'any']['share_of_weight'])); about('mostly of about $10^8$ suns at about 100','8',K[L,new,'any']['log_mass50'],.15); about('mostly of about $10^8$ suns at about 100','100',K[L,new,'any']['closest50'],10); about('mostly of about $10^8$ suns at about 100','100',K[W,new,'any']['closest50'],10)
yes('nine tenths outside the ranges of 2019','Nine tenths of these are outside' in T and all(.88<K[g,'younger and outside the ranges of 2019','any']['share_of_weight']/K[g,new,'any']['share_of_weight']<.95 for g in(L,W))); yes('all beyond 500 pc are recent',all(K[g,'500 pc or more behind, younger','any']['share_of_weight']/K[g,'500 pc or more behind','any']['share_of_weight']>.995 for g in(L,W)))
for s,g,k in(('170',L,'dist16'),('360',L,'dist84'),('160',W,'dist16'),('280',W,'dist84')): about('give 170 to 360\\,pc, and 160 to 280\\,pc in the modern Galaxy',s,K[g,old,'any'][k],6)
yes('the flybys that agree lie within about 50 pc','within about 50\\,pc of the stream' in T and max(abs(K[L,'all','any'][k]) for k in('agree_dist2.5','agree_dist97.5'))<51); q3=J['log19_v']['across30']; ck('this is 0.12 to 0.24\\masyr',('0.12',q3[1]),('0.24',q3[3])); about('in GD-1 it is 0.035 out of 13.0','13.0',abs([float(r['mu_along']) for r in C('stream_track.csv') if r['phi1']=='-32.0'][0]),.15)
def share(g,test,runs='1234'):   # from the 4,000 draws kept of each run, runs weighted by their effective number
    s=w=0.
    for k in runs:
        e=float([r for r in RUN if r['galaxy']==g and r['seed']==k][0]['effective']); w+=e; s+=e*sum(float(y['weight']) for y in Y if y['galaxy']==g and y['seed']==k and test(y))
    return s/w
z=lambda y:y['along_m31.5'] not in('','nan') and float(y['along_m31.5'])<.05
print('from the kept draws: share that agrees %.4f (2019) %.4f (modern); below +0.05: %.3f %.3f'%(share('log19',lambda y:float(y['chance'])>.0027),share('modern',lambda y:float(y['chance'])>.0027),share('log19',z),share('modern',z)))
far=lambda y:y['dist_m31.5'] not in('','nan') and float(y['dist_m31.5'])>=150; yes('most flybys put the spur 150 pc or more behind',min(share('log19',far),share('modern',far))>.75); print('150 pc or more behind: %.2f %.2f'%(share('log19',far),share('modern',far))); yes('share from the kept draws',abs(share('log19',lambda y:float(y['chance'])>.0027)-O['share'])<.004); about('About 4 per cent of the family have an offset below $+0.05$','4',100*share('log19',z),1.)
c=rd('check/offset.log')+rd('check/distance.log')+rd('check/family.log')+rd('check/r10_dist.log'); yes('numbers of the check',all(x in c for x in('(-0.028 +- 0.014 +- 0.015): -15 +- 17 pc','213 +- 266 pc','spur 42','0.0005','0.0159','0.0104'))); med=[re.search(r'at -31\.5 ([-\d./]+)',l).group(1).split('/')[2] for l in rd('check/family.log').split('\n') if l.startswith('  picture  ')]; ck('($+0.47$ and $+0.46$ in the check)',('+0.47',med[2]),('+0.46',med[3])); d=re.search(r'log19 phi1 -31\.5.*?dist q ([\d/-]+)',c).group(1).split('/'); about('the check 150 to 320\\,pc','150',float(d[1]),5); about('the check 150 to 320\\,pc','320',float(d[3]),5)
yes('the first claim is in the file of the first run','9.6, 7.6 and 9.6 sigma' in T and all(x in rd('programs/first_run/data/open.log') for x in('+46.4','+28.9','+46.2')))
for f,k in(('RULE.md','9e337e7feab00d35'),('RULE2.md','894ccd02efc11485')): yes('hash of '+f,hashlib.sha256(open('rules/'+f,'rb').read()).hexdigest().startswith(k) and k in T)
print('numbers checked: %d, wrong: %d'%(n,bad)); raise SystemExit(bad>0)
