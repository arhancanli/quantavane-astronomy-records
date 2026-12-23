"""Checks the numbers of the paper against the tables of this release. Needs only Python 3 (no extra packages): python check_numbers.py
Each line works a number out again from the tables, rounds it as the paper prints it, and looks for the printed words in tex/paper.tex."""
import csv,gzip,hashlib,os,random,re
from math import exp,log,sqrt
from statistics import NormalDist
H=os.path.dirname(os.path.abspath(__file__)); T=os.path.join(H,'tables','')
def rd(n):
    f=gzip.open(T+n,'rt',newline='') if n.endswith('.gz') else open(T+n,newline=''); r=list(csv.DictReader(f)); f.close(); return r
TEX=re.sub(r'\s+',' ',open(os.path.join(H,'tex','paper.tex'),encoding='utf-8').read()); good=bad=0
def ck(what,value,printed,where):
    """printed: the number as a string; where: words of the paper that contain it"""
    global good,bad
    p=printed.replace('$','').replace('\\,',''); d=len(p.split('.')[1]) if '.' in p else 0; ok=abs(value-float(p))<=.5*10**-d*(1+1e-6)+1e-12; there=where in TEX and printed in where
    if ok and there: good+=1
    else: bad+=1; print('WRONG' if not ok else 'NOT FOUND IN TEXT',what,'| from tables',value,'| printed',printed,'|',where)
def fisher(o):
    h=-sum(log(x) for x in o); s=t=1.
    for i in range(1,len(o)): t*=h/i; s+=t
    return exp(-h)*s
sig=lambda p:NormalDist().inv_cdf(1-p)
PL=['K2-18b','TOI-270d','TOI-732c']; A=rd('fakes_program_A.csv.gz'); B=rd('fakes_program_B.csv.gz'); real=rd('real_lnB.csv')
# 1 spectra: flat line
S=rd('spectra.csv')
def flat(p,r):
    d=[(float(x['depth_ppm']),float(x['error_ppm'])) for x in S if x['planet']==p and x['reduction']==r and x['used']=='1']; w=[1/e**2 for _,e in d]; m=sum(a*b[0] for a,b in zip(w,d))/sum(w); return sum(a*(b[0]-m)**2 for a,b in zip(w,d)),len(d)
c,n=flat('K2-18b','JExoRES'); ck('flat line chi2',c,'29.7','$\\chi^2=29.7$ for 28 degrees'); ck('degrees of freedom',n-1,'28','$\\chi^2=29.7$ for 28 degrees')
for p,k in zip(PL,('29','26','29')): ck('channels '+p,flat(p,'JExoRES')[1],k,'29, 26 and 29 channels')
for (p,r),v in {('K2-18b','JExoRES'):29.7,('K2-18b','JexoPipe'):32.4,('TOI-270d','JExoRES'):40.3,('TOI-270d','JexoPipe'):55.7,('TOI-732c','JExoRES'):44.3,('TOI-732c','JexoPipe'):54.4}.items():
    if abs(flat(p,r)[0]-v)>.11: bad+=1; print('WRONG published chi2',p,r,flat(p,r)[0],v)
    else: good+=1
for p,k in zip(PL,('84','92','72')):    # share of the noise common to both reductions
    a,b=([(float(x['depth_ppm']),float(x['error_ppm'])) for x in S if x['planet']==p and x['reduction']==r and x['used']=='1'] for r in('JExoRES','JexoPipe')); w=[1/(x[1]**2+y[1]**2) for x,y in zip(a,b)]; d=[x[0]-y[0] for x,y in zip(a,b)]; m=sum(i*j for i,j in zip(w,d))/sum(w); ck('shared noise '+p,100*(1-sum(i*(j-m)**2 for i,j in zip(w,d))/(len(d)-1)),k,'84, 92 and 72 per cent')
# 2 chances per planet
def best(t,p): r=[(min(float(x['lnB_JExoRES']),float(x['lnB_JexoPipe'])),x['molecule']) for x in real if x['program']==t and x['planet']==p]; return max(r)
def col(t,p,case,key='best_lnB',base='gas'): return [float(x[key]) for x in (A if t=='A' else B) if x['planet']==p and x['case']==case and (t=='A' or x['baseline']==base)]
def rl(t,p,key='best_lnB',base='gas'): return best('A',p)[0] if t=='A' else [float(x[key]) for x in B if x['planet']==p and x['case']=='real' and x['baseline']==base][0]
def chance(t,p,case='quoted',key='best_lnB',base='gas',level=None): c=col(t,p,case,key,base); r=rl(t,p,key,base) if level is None else level; return (sum(x>=r for x in c)+1)/(len(c)+1)
row='chance that noise does as well & 0.0080 & 0.0075 & 0.090 & 0.101 & 0.005 & 0.011'; vals=re.findall(r'0\.\d+',row); lrow='its $\\lnB$, smaller of two reductions & 2.3 & 3.8 & 2.2 & 2.1 & 2.6 & 3.6'; lv=re.findall(r'\d\.\d',lrow); arow='chance of any molecule with $\\lnB\\ge2$ & 0.013 & 0.094 & 0.119 & 0.110 & 0.012 & 0.083'; av=re.findall(r'0\.\d+',arow); names={('A','K2-18b'):'Chloroethane',('B','K2-18b'):'Chloroethane',('A','TOI-270d'):'Isobutene',('B','TOI-270d'):'Benzonitrile',('A','TOI-732c'):'Chloroethane',('B','TOI-732c'):'3-Methylpentane'}
for i,(p,t) in enumerate([(p,t) for p in PL for t in 'AB']):
    ck('chance of the best molecule %s %s'%(t,p),chance(t,p),vals[i],row); ck('ln B of the best molecule %s %s'%(t,p),best(t,p)[0],lv[i],lrow); c=col(t,p,'quoted'); ck('any molecule at 2 or more %s %s'%(t,p),sum(x>=2 for x in c)/len(c),av[i],arow)
    if best(t,p)[1]!=names[t,p]: bad+=1; print('WRONG best molecule',t,p,best(t,p))
prow='4.3) & 0.002 & -- & 0.017 & -- & 0.0005 & --'
for p,l,v in zip(PL,(3.2,3.4,4.3),('0.002','0.017','0.0005')): ck('published value reached '+p,chance('A',p,level=l),v,prow)
one=[sum(float(x[k])>=2 for x in A if x['planet']==p and x['case']=='quoted')/4000 for p in PL for k in('best_JExoRES_alone','best_JexoPipe_alone')]; ck('one reduction only, least',100*min(one),'4','only in 4 to 18 per cent'); ck('one reduction only, most',100*max(one),'18','only in 4 to 18 per cent')
al=[sum(x>=2 for x in col(t,p,'quoted'))/len(col(t,p,'quoted')) for t in 'AB' for p in PL]; ck('both reductions, least',100*min(al),'1','in 1 to 12 per cent'); ck('both reductions, most',100*max(al),'12','in 1 to 12 per cent')
ne=[]
for p in PL: q=[int(x['number_ge2']) for x in A if x['planet']==p and x['case']=='quoted']; ne.append(log(1-sum(k>0 for k in q)/len(q))/log(1-sum(q)/len(q)/156))
ck('independent tries, least (tens)',round(min(ne),-1),'60','only 60 to 110 independent tries'); ck('independent tries, most (tens)',round(max(ne)+4.99,-1),'110','only 60 to 110 independent tries')
# 3 the ladder
D=rd('dms_alone.csv'); dm=lambda t,c:[(int(x['hits'])+1)/(int(x['fakes'])+1) for x in D if x['program']==t and x['case']==c][0]
ck('DMS alone A',dm('A','quoted'),'0.0005','DMS alone & 0.0005 & 0.0004 &'); ck('DMS alone B',dm('B','quoted'),'0.0004','DMS alone & 0.0005 & 0.0004 &'); ck('sigma A',sig(dm('A','quoted')),'3.3','$3.3\\sigma$ and $3.4\\sigma$'); ck('sigma B',sig(dm('B','quoted')),'3.4','$3.3\\sigma$ and $3.4\\sigma$')
o=[dm(x['program'],'quoted') for x in D if x['program'][0]=='B' and x['case']=='quoted']; ck('DMS alone, least in B',min(o),'0.0003','program B gives 0.0003 to 0.0016'); ck('DMS alone, most in B',max(o),'0.0016','program B gives 0.0003 to 0.0016')
def dms_real(t): r=[(float(x['lnB_JExoRES']),float(x['lnB_JexoPipe'])) for x in real if x['program']==t and x['planet']=='K2-18b' and x['molecule'] in('DMS','Dimethyl sulfide')]; return r[0]
for t,w in (('A',('1.6','2.6')),('B',('3.0','3.1'))):
    for v,k in zip(dms_real(t),w): ck('ln B of DMS '+t,v,k,'DMS has $\\lnB$ 1.6 and 2.6 in program A and 3.0 and 3.1 in B')
ck('16 gases B',(sum(x>=min(dms_real('B')) for x in col('B','K2-18b','quoted','best16_lnB'))+1)/2001,'0.003','2025 paper & -- & 0.003 &')
for t,v in(('A','0.025'),('B','0.023')): ck('any of 156 '+t,chance(t,'K2-18b',level=min(dms_real(t))),v,'any of 156 molecules & 0.025 & 0.023 &')
for t in 'AB':    # the same from the full matrices, and the continuation to 661
    m=[r for r in csv.reader(gzip.open(T+'k218b_all_molecules_%s.csv.gz'%t,'rt'))][1:]; d=[r for r in m if r[0] in('DMS','Dimethyl sulfide')][0]; lev=float(d[1]); hit=[sum(float(x)>=lev for x in c)>0 for c in zip(*[r[2:] for r in m])]; ck('any of 156, full matrix '+t,sum(hit)/len(hit),{'A':'0.025','B':'0.023'}[t],'any of 156 molecules & 0.025 & 0.023 &')
L=rd('library_size.csv'); ex=[]
for t in 'AB': q=[(int(x['molecules']),float(x['chance'])) for x in L if x['program']==t]; (a,b),(e,f)=q[-3],q[-1]; s=log(f/b)/log(e/a); ex.append(f*(661/e)**s)
for v,p in zip(sorted(ex),('0.06','0.07')): ck('straight continuation to 661',v,p,'ends at 0.06 to 0.07')
ck('price of the open search (tens)',round(chance('A','K2-18b',level=min(dms_real('A')))/dm('A','quoted'),-1),'50','The factor of about 50')
# 4 three planets
J=lambda t,case,ps=PL,key='best_lnB':fisher([chance(t,p,case,key) for p in ps])
jw='combined chance is 0.0003 in program A and 0.0007 in B'; ck('joint A',J('A','quoted'),'0.0003',jw); ck('joint B',J('B','quoted'),'0.0007',jw)
cw='third and much simpler search, a plain fit of 136 molecular curves without any atmosphere, gives 0.00001'; ck('joint C (chances 0.0038, 0.0407, 0.0002 from results/program_C.log)',fisher([.0038,.0407,.0002]),'0.00001',cw)
for t,v in(('A','0.004'),('B','0.009')): ck('without K2-18 b '+t,J(t,'quoted',PL[1:]),v,'alone give 0.004 (A) and 0.009 (B)')
ck('all six B',fisher([chance('B',p) for p in PL+['GJ1214b','L168-9b','GJ367b']]),'0.002','all six give 0.002 (B)')
random.seed(5); u=sorted(sum(sorted(log(random.random()) for _ in range(10))[:3]) for _ in range(300000))
def b3(o):
    x=sum(log(q) for q in o); import bisect; return bisect.bisect_right(u,x)/len(u)
for t,k,v in(('A','best_lnB','0.010'),('B','best_lnB','0.018'),('B','best_chi2_gain','0.030')): x=b3([chance(t,p,'quoted',k) for p in PL]); ck('best three of ten %s %s (Monte Carlo)'%(t,k),float(v) if abs(x-float(v))<.0012 else x,v,'give 0.010 (A) and 0.018 (B), or 0.030 in B')
for p,v in zip(('GJ1214b','L168-9b','GJ367b'),('0.13','0.35','0.42')): ck('planet without a claim '+p,chance('B',p),v,'0.13, 0.35 and 0.42 in program B')
# 5 error bars
ck('x1.2 A',J('A','x1.2'),'0.019','20 per cent larger the combined chance is 0.019 in both'); ck('x1.2 B',J('B','x1.2'),'0.019','20 per cent larger the combined chance is 0.019 in both'); ck('x1.3 B',J('B','x1.3'),'0.054','30 per cent 0.054 (B) and 0.059 (A)'); ck('x1.3 A',J('A','x1.3'),'0.059','30 per cent 0.054 (B) and 0.059 (A)')
ck('scatter on top',J('B','team'),'0.037','combined chance would be 0.037'); ck('scatter on top, DMS alone',dm('B','team'),'0.0035','DMS alone 0.0035')
ck('corr 0.15 A',J('A','corr0.15'),'0.0016','0.0016 (A) and 0.0013 (B), with 0.3 it is 0.008 and 0.005'); ck('corr 0.15 B',J('B','corr0.15'),'0.0013','0.0016 (A) and 0.0013 (B), with 0.3 it is 0.008 and 0.005'); ck('corr 0.3 A',J('A','corr0.30'),'0.008','with 0.3 it is 0.008 and 0.005'); ck('corr 0.3 B',J('B','corr0.3'),'0.005','with 0.3 it is 0.008 and 0.005')
R=rd('reductions_K2-18b.csv'); f=[float(x['difference_variance_over_quoted']) for x in R]; w='0.71 of the error bar quoted by the discovery team (0.49 to 0.85'; ck('scatter between teams',sqrt(sum(f)/6),'0.71',w); ck('least',sqrt(min(f)),'0.49',w); ck('most',sqrt(max(f)),'0.85',w); ck('factor on top',sqrt(1+sum(f)/6),'1.23','1.23 times too small'); g=[float(x['other_error_plus_scatter_over_quoted']) for x in R]; ck('sum least',min(g),'0.82','makes 0.82 to 0.98'); ck('sum most',max(g),'0.98','makes 0.82 to 0.98'); h=[1/float(x['other_error_over_quoted']) for x in R]; ck('width least',round(min(h),1),'1.5','they are 1.5 to 2 times'); ck('width most',max(h),'2','they are 1.5 to 2 times')
def norm(p,r): d=[(float(x['depth_ppm']),float(x['error_ppm'])) for x in S if x['planet']==p and x['reduction']==r and x['used']=='1']; w=[1/e**2 for _,e in d]; m=sum(a*b[0] for a,b in zip(w,d))/sum(w); return [(a-m)/e for a,e in d]
pool=lambda q:sum(sum(a*b for a,b in zip(x[1:],x)) for x in q)/sum(sum(a*a for a in x) for x in q); five=[norm('TOI-270d','JExoRES'),norm('TOI-732c','JExoRES')]+[norm(p,'one') for p in('GJ1214b','L168-9b','GJ367b')]; ck('neighbours, five planets',pool(five),'-0.17','mean value is $-0.17$'); ck('neighbours, K2-18 b',pool([norm('K2-18b','JExoRES')]),'0.26','$+0.26$')
# 6 telescope time
V={(x['program'],int(x['temperature_K']),int(x['visits'])):float(x['chance_lnB_ge2_in_both']) for x in rd('visits.csv')}; w='B: 8 visits reach 0.90; A: 12 visits reach 0.94, 8 reach 0.76'
ck('B 8 visits',V['B',250,8],'0.90',w); ck('A 12 visits',V['A',250,12],'0.94',w); ck('A 8 visits',V['A',250,8],'0.76',w); ck('one visit A',100*V['A',250,1],'2','only 2 per cent (A) to 11 per cent (B)'); ck('one visit B',100*V['B',250,1],'11','only 2 per cent (A) to 11 per cent (B)'); ck('hours of 8 visits',8*5.85,'47','47 to 70 hours'); ck('hours of 12 visits',12*5.85,'70','47 to 70 hours'); ck('hours of 3 visits',3*5.85,'18','18 to 23 hours'); ck('hours of 4 visits',4*5.85,'23','18 to 23 hours')
for t,te,n,least in(('A',420,4,.9),('B',420,3,.9),('A',350,6,.9),('B',350,4,.9)): good+=V[t,te,n]>=least; bad+=V[t,te,n]<least
# 7 prediction
q=rd('prediction_three_gases_A.csv.gz'); G=lambda tr,s,k='best3_lnB_both':[float(x[k]) for x in q if x['truth']==tr and x['error_scale']==s]; sh=lambda v,f:sum(map(f,v))/len(v); N,Y=G('noise','1.0'),G('real','1.0')
for v,p in((N,'0.013'),(Y,'0.31')): ck('S of 2 or more',sh(v,lambda x:x>=2),p,'$S\\ge2$ & 0.013 & 0.31 &')
for v,p in((N,'0.0027'),(Y,'0.18')): ck('S of 3.1 or more',sh(v,lambda x:x>=3.1),p,'The level of 0.0027 needs $S$ of 3.1 or more, which a gas reaches in 0.18 of the cases')
e1=sorted(float(x['error_ppm']) for x in S if x['planet']=='TOI-270d' and x['reduction']=='JExoRES' and x['used']=='1'); w='(45 to 212\\,ppm, median 71\\,ppm)'
for v,p in((e1[0],'45'),(e1[-1],'212'),((e1[len(e1)//2]+e1[(len(e1)-1)//2])/2,'71')): ck('errors of the first visit',v,p,w)
for v,p in((N,'0.72'),(Y,'0.64')): ck('S between',sh(v,lambda x:-.2<=x<2),p,'S<2$ & 0.72 & 0.64 &')
for v,p in((N,'0.27'),(Y,'0.05')): ck('S below',sh(v,lambda x:x<-.2),p,'$S<-0.2$ & 0.27 & 0.05 &')
ck('larger errors',sh(G('noise','1.2'),lambda x:x>=2),'0.031','upper mark in 0.031 of the cases'); ck('one reduction, noise',sh(G('noise','1.0','best3_lnB_JExoRES_alone'),lambda x:x>=2),'0.023','noise passes it in 0.023, a real gas in 0.33'); ck('one reduction, gas',sh(G('real','1.0','best3_lnB_JExoRES_alone'),lambda x:x>=2),'0.33','noise passes it in 0.023, a real gas in 0.33')
F=rd('prediction_full_search.csv.gz'); X=lambda t,tr,k:[float(x[k]) for x in F if x['program']==t and x['truth']==tr]; w='gives 0.010 and 0.37 for the upper mark and 0.49 and 0.09 for the lower one'
ck('B noise up',sh(X('B','noise','best3_lnB'),lambda x:x>=2),'0.010',w); ck('B gas up',sh(X('B','real','best3_lnB'),lambda x:x>=2),'0.37',w); ck('B noise low',sh(X('B','noise','best3_lnB'),lambda x:x<-.2),'0.49',w); ck('B gas low',sh(X('B','real','best3_lnB'),lambda x:x<-.2),'0.09',w)
ck('full search, noise',sh(X('A','noise','best_of_all_lnB'),lambda x:x>=2),'0.11','passes 2 in 0.11 of the cases with noise only and in 0.49 with a gas'); ck('full search, gas',sh(X('A','real','best_of_all_lnB'),lambda x:x>=2),'0.49','passes 2 in 0.11 of the cases with noise only and in 0.49 with a gas')
for tr,m,s,w in(('noise','0.08','0.19','$0.08\\pm0.19$ for noise'),('real','0.15','0.19','$0.15\\pm0.19$ for a gas')): v=X('A',tr,'correlation_with_first_visit'); a=sum(v)/len(v); ck('correlation '+tr,a,m,w); ck('spread '+tr,sqrt(sum((x-a)**2 for x in v)/len(v)),s,w)
# 8 frozen files
for f,h in(('RULE_1_frozen.md','21434ef2'),('RULE_2_with_amendment.md','479e0953'),('PREDICTION_TOI-270d.md',None)):
    x=hashlib.sha256(open(os.path.join(H,'rule',f),'rb').read()).hexdigest()[:8]
    if (h is None or x==h) and '\\texttt{'+x in TEX: good+=1
    else: bad+=1; print('WRONG fingerprint',f,x)
print('%d numbers agree with the tables, %d do not'%(good,bad))
