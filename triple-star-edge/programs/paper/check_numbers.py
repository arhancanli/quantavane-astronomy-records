"""Checks the numbers of the paper against the files, with its own reading of the tables (it does not use the programs that made them).
Part 1: statements of the text. Each entry: the words as they stand in tex/paper.tex, and the value worked out here from the files.
Part 2: the numbers that come in through tex/numbers.tex. Part 3: the table of systems near the edge and the table of velocities.
Part 4: every other number in the text must be on the list of numbers that are quoted from other papers, or are settings of the programs."""
import csv,re,os,math,json,datetime as dt,collections
import numpy as np
H=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..',''); D=H+'data/'; Rz=D+'results/'; T=open(H+'tex/paper.tex').read(); NUM=dict(re.findall(r'\\newcommand\{\\(\w+)\}\{(.*)\}\n',open(H+'tex/numbers.tex').read())); bad=[]; n=0
val=lambda s: float(s.replace('$-$','-').replace('\\,','').replace('{','').replace('}',''))
def eq(name,paper,calc,tol):
    global n; n+=1; ok=abs(paper-calc)<=tol
    if not ok: bad.append(name)
    print('%-4s %-64s paper %-10g files %.4g'%('ok' if ok else 'BAD',name[:64],paper,calc))
def say(text,*pairs):
    """text must stand in the paper; pairs = (paper number, value from the files, tolerance)"""
    global n
    if text not in re.sub(r'\s+',' ',T): bad.append('missing: '+text); print('BAD  not in the paper:',text); return
    for a,b,t in pairs: eq(text,a,b,t)
f=lambda x: float(x) if x not in('',None,'null') else float('nan'); rows=lambda p:list(csv.DictReader(open(p)))
S=rows(H+'tables/edge_sample.csv'); st=[r for r in S if r['strict_flag']=='1']; N=rows(H+'tables/near_edge.csv'); MO=[r for p in('mo.csv','mo_supp.csv') for r in rows(D+p) if r['solution_type']=='OrbitalAlternativeMultiple']; V={r['source_id']:r for r in rows(D+'val.csv')}
lim=lambda e,q:4.68*(1+q)**.1*(1+e)**.6*(1-e)**-1.8; x=lambda r:math.log10(f(r['period_ratio'])/(lim(f(r['e_out']),f(r['mass_ratio_out']))*2.8**1.5/4.68)); X=[x(r) for r in st]; XA=[x(r) for r in S]
STAR='5631957531114701056'
# part 2: macros
eq('stars with two orbits',val(NUM['NnTwo']),len(MO),0); eq('strict',val(NUM['NnStrict']),sum(V.get(r['source_id'],{}).get('strict_sample')=='true' for r in MO),0); eq('first sample',val(NUM['NnFirst']),len(rows(D+'A.csv')) and sum(r['gold']=='1' and V.get(r['source_id'],{}).get('strict_sample')=='true' for r in rows(D+'A.csv')),0); eq('second sample',val(NUM['NnSec']),len(st),0); eq('without the flag',val(NUM['NnAll']),len(S),0)
def own(r):   # selection of the second program, read again from the Gaia table
    a,b=('','2') if f(r['period'])<f(r['period2']) else ('2',''); g=lambda k,s:f(r[k+s]); e=lambda k,s:f(r[k+s+'_error']); return g('semi_major_axis',a)>8*e('semi_major_axis',a) and g('semi_major_axis',b)>8*e('semi_major_axis',b) and e('period',a)<.1*g('period',a) and e('period',b)<.1*g('period',b) and e('eccentricity',b)<.15 and g('period',b)<4000 and f(r['parallax'])>0 and g('eccentricity',b)<.9
eq('without the flag, chosen again from the Gaia table',val(NUM['NnAll']),sum(own(r) for r in MO),0); eq('below 0.89, second program',val(NUM['Nseen']),sum(v<math.log10(.89) for v in X),0); eq('below 0.89, first program',val(NUM['NseenF']),sum(f(r['x_MA01'])<-.05 for r in rows(D+'A.csv') if r['gold']=='1' and V.get(r['source_id'],{}).get('strict_sample')=='true'),0)
rg=np.random.default_rng(5); Pi=np.array([f(r['P_in_d']) for r in st]); Po=np.array([f(r['P_out_d']) for r in st]); eo=np.array([f(r['e_out']) for r in st]); q=np.array([f(r['mass_ratio_out']) for r in st]); I=rg.integers(0,len(st),(400,len(st))); R=Po[None]/Pi[I]; xr=np.log10(R/(2.8**1.5*(1+q)**.1*(1+eo)**.6*(1-eo)**-1.8)); u=(R>1.25)&(1/Pi[I]-1/Po[None]>.0015); eq('random pairs below 0.89',val(NUM['Nrand']),((xr<math.log10(.89))&u).sum()/400,1.5); eq('random pairs, only the 20 per cent rule',val(NUM['Nrandall']),((xr<math.log10(.89))&(R>1.25)).sum()/400,1.5)
L=[l.split(None,7) for l in open(D+'sim.txt')]; sx=np.array([float(l[0]) for l in L]); sR=np.array([float(l[4]) for l in L]); ok=np.array([l[7][:2]=='ok' for l in L]); eq('invented triples',val(NUM['Simn']),len(L),0)
for k,a,b in(('Sa',-.6,-.4),('Sb',-.4,-.25),('Sc',-.25,-.15),('Sd',-.15,-.05),('Se',-.05,.05),('Sf',.05,.15),('Sg',.15,.3)): m=(sx>=a)&(sx<b); eq('found at %.2f to %.2f dex'%(a,b),val(NUM[k]),100*ok[m].mean(),.51)
w=np.ones_like(R)
for k,a,b in(('Qa',1.3,2),('Qb',2,3),('Qc',3,4),('Qd',4,6),('Qe',6,9)): m=(sR>=a)&(sR<b); eq('found at ratio %g to %g'%(a,b),val(NUM[k]),100*ok[m].mean(),.51)
for a,b in((1,2),(2,3),(3,4),(4,6)): m=(sR>=max(a,1.3))&(sR<b); w[(R>=a)&(R<b)]=ok[m].mean()/ok[sR>=6].mean()
eq('random pairs after the losses',val(NUM['NrandW']),(w*((xr<math.log10(.89))&u)).sum()/400,2); xrec=np.array([float(l[7].split()[1]) if o else np.nan for l,o in zip(L,ok)]); eq('found below',val(NUM['Simbelow']),(ok&(sx<-.05)).sum(),0); eq('moved',val(NUM['Simmoved']),(ok&(sx<-.05)&(xrec>0)).sum(),0)
B={l.split(';')[0]:l.strip().split(';') for p in('a','b','c') for l in open(Rz+'boot_%s.txt'%p)}
K={'Es':'strict','Ea':'without the flag','Eh':'Pin above 30 d','El':'Pin below 30 d','Eah':'all, Pin above 30 d','Eal':'all, Pin below 30 d'}
for i,b in enumerate(('0.0 to 0.1','0.1 to 0.2','0.2 to 0.3','0.3 to 0.5','0.5 to 0.9')): K['Bs'+'abcde'[i]]='e_out '+b; K['Ba'+'abcde'[i]]='all, e_out '+b
for k,b in K.items(): d=np.array([float(z) for z in B[b][6].split()]); eq('edge, '+b,val(NUM[k]),10**float(B[b][2]),.0051); eq('error of it',val(NUM[k+'E']),10**float(B[b][2])*math.log(10)*d.std(),.0061)
d1,d2=[np.array([float(z) for z in B[k][6].split()]) for k in('Pin above 30 d','Pin below 30 d')]; eq('difference at 30 days in sigma',val(NUM['Hsig']),(float(B['Pin below 30 d'][2])-float(B['Pin above 30 d'][2]))/math.hypot(d1.std(),d2.std()),.06); d1=np.array([float(z) for z in B['all, Pin below 30 d'][6].split()]); eq('redrawn, low',val(NUM['EalLo']),10**np.percentile(d1,16),.006); eq('redrawn, high',val(NUM['EalHi']),10**np.percentile(d1,84),.006)
ew=[l.strip().split(';') for l in open(Rz+'edge_without.txt')]; say('changes these numbers by at most 0.02',(.02,max(abs(10**float(ew[k][2])-10**float(B[b][2])) for k,b in((0,'strict'),(1,'strict'),(2,'without the flag'))),.006))
G=[(float(r['ratio_over_MA01']),r['end'],float(r['life_outer_orbits']),r['first_10percent_change_outer_orbits'],float(r['e_out'])) for r in rows(H+'tables/integrations_flat.csv')]; eq('flat triples calculated',val(NUM['Gn']),len(G),0)
def half(y):   # place where half survive: best single-step logistic on a grid
    g=np.array([a[0] for a in G]); lx=np.log10(g); y=np.array(y,float); best=min(((np.logaddexp(0,-(lx-c)/s*(2*y-1)).sum(),c) for c in np.arange(-.13,.02,.001) for s in(.01,.015,.02,.025,.03,.035,.04,.05,.06))); return 10**best[1]
eq('half break, 100 orbits',val(NUM['GaM']),half([not(a[1][:4]!='kept' and a[2]<100) and not(a[3]!='' and float(a[3])<100) for a in G]),.011); eq('half break, 1000',val(NUM['GbM']),half([not(a[1][:4]!='kept' and a[2]<1000) for a in G]),.011); eq('half break, 10000',val(NUM['GcM']),half([a[1][:4]=='kept' for a in G]),.011)
e=np.linspace(0,.5,51); eq('power of the 2001 formula',val(NUM['Mpow']),np.polyfit(-np.log10(1-e),np.log10((1+e)**.6*(1-e)**-1.8),1)[0],.02)
P=json.load(open(Rz+'profile.json')); eq('chi2, two ellipses',val(NUM['Ck']),P['free'],.06); eq('near the edge, all',val(NUM['Nnear']),len(N),0); eq('near the edge, strict',val(NUM['NnearS']),sum(r['strict_flag']=='1' for r in N),0); eq('near the edge, counted again',val(NUM['Nnear']),sum(v<math.log10(1.128) for v in XA),0)
imp=rows(H+'tables/impossible_solutions.csv'); eq('impossible solutions',val(NUM['Nimp']),len(imp),0)
s0=[r for r in S if r['source_id']==STAR][0]; eq('the star against 2001',val(NUM['Sr']),10**x(s0),.005)
# velocities of the star, own calculation from the draws of the refit: z part of the orbit from the elements, derivative by differences
OA=np.load(D+'mc_%s.npy'%STAR); O=OA[::4]
def los(t,P_,e_,a,inc,w_,m0,plx):
    M=2*np.pi*t/P_-m0; E=M.copy()
    for _ in range(60): E=E-(E-e_*np.sin(E)-M)/(1-e_*np.cos(E))
    X=np.cos(E)-e_; Y=np.sqrt(1-e_**2)*np.sin(E); w_=np.radians(w_); return a/plx*np.sin(np.radians(inc))*(X*np.sin(w_)+Y*np.cos(w_))
def vel(j,sg): t=j-2457936.875; h=.05; z=lambda t:-los(t,*[O[:,i] for i in(0,1,2,3,5,13,12)])+sg*los(t,*[O[:,i] for i in(6,7,8,9,11,14,12)]); return (z(t+h)-z(t-h))/(2*h)*1731.4568
j1=2461406.5+(dt.date(2027,2,15)-dt.date(2027,1,1)).days; j2=2461406.5+(dt.date(2027,5,1)-dt.date(2027,1,1)).days
d=vel(j2,1)-vel(j1,1); eq('change with two ellipses, tilt 172',val(NUM['Kup']),np.median(d),.12); d=vel(j2,-1)-vel(j1,-1); eq('change with two ellipses, tilt 116',val(NUM['Kdn']),-np.median(d),.12); outer=(vel(j2,1)+vel(j2,-1)-vel(j1,1)-vel(j1,-1))/2
for k,node in(('Rup','listed'),('Rdn','turned')): z=np.load(Rz+'nbody_draws_%s.npz'%node); ds=list(z['days']+2457936.875); c=z['v'][:,ds.index(j2)]-z['v'][:,ds.index(j1)]; eq('change with three bodies, '+node,val(NUM[k]),abs(np.median(c)),.051); eq('error of it',val(NUM[k+'E']),(np.percentile(c,84)-np.percentile(c,16))/2,.051)
# part 1: numbers written into the text
rob=open(Rz+'robust.log').read(); rat=lambda t:float(re.search(re.escape(t)+r'.*?\(ratio (\S+)\)',rob)[1]); C=lambda p:collections.Counter(l.split()[1] for l in open(D+'nb/%s.out'%p)); surv=lambda p:[l.split()[1]=='0' for l in open(D+p+'.out')]
say('there are 1065 and 37 of them',(1065,sum(r['solution_type']=='OrbitalAlternativeMultiple' for r in rows(D+'mo.csv')),0),(37,sum(r['solution_type']=='OrbitalAlternativeMultiple' for r in rows(D+'mo_supp.csv')),0))
say('0.90 for 60 to 300 days and 1.10 below 60 days',(.90,rat('P_in 60-300'),.005),(1.10,rat('P_in<60'),.005))
say('The first program selects 637 of them',(637,sum(r['gold']=='1' for r in rows(D+'G.csv')),0))
dl=[l.split() for l in open(D+'nb/dl.out')]; sh=[100*np.mean([c[1]=='0' and float(c[10])>=.0055 for c in dl if c[0].split(':')[2]==s]) for s in('0.9','0.85','0.8','0.75','0.7')]; say('(46 runs per step). With 0.90, 0.85, 0.80, 0.75 and 0.70 of the real outer period, 87, 67, 48, 22 and 7 per cent survive',(46,sum(c[0].split(':')[2]=='0.8' for c in dl),0),*[(a,b,.51) for a,b in zip((87,67,48,22,7),sh)])
say('For the 23 of them',(23,len({c[0].split(':')[0] for c in dl}),0)); say('survive in all 40 runs',(40,C('c1b')['0'],0)); say('all 60 runs with half',(60,sum(v for k,v in C('c2b').items() if k!='0'),0)); say('19 known compact triples',(19,len({l.split()[0].split(':')[0] for l in open(D+'nb/c1b.out')}),0))
q=json.load(open(Rz+'facts1.json')); md=lambda k:(np.median(OA[:,k]),OA[:,k].std()); 
say('The periods are $149.05\\pm0.17$ and $1077.8\\pm0.7$ days, the eccentricities $0.31\\pm0.06$ and $0.259\\pm0.004$, and the inclinations $33.7^\\circ\\pm5.9^\\circ$ and $148.8^\\circ\\pm0.4^\\circ$',*[(a,md(k)[i],t) for a,k,i,t in((149.05,6,0,.03),(.17,6,1,.02),(1077.8,0,0,.11),(.7,0,1,.06),(.31,7,0,.008),(.06,7,1,.006),(.259,1,0,.0007),(.004,1,1,.0006),(33.7,9,0,.45),(5.9,9,1,.45),(148.8,3,0,.08),(.4,3,1,.06))])
r_=np.radians; cj=lambda g:np.degrees(np.arccos(np.clip(np.cos(r_(O[:,3]))*np.cos(r_(O[:,9]))+g*np.sin(r_(O[:,3]))*np.sin(r_(O[:,9]))*np.cos(r_(O[:,4]-O[:,10])),-1,1))); a=np.percentile(cj(-1),[5,50,95]); b=np.percentile(cj(1),[5,50,95]); say('here $172^\\circ$ (165 to 177, 90 per cent) and $116^\\circ$ (108 to 127)',*[(p,c,.7) for p,c in zip((165,172,177,108,116,127),(*a,*b))])
nr={r['source_id']:r for r in N}; z=nr[STAR]; say('The primary has 0.87 solar masses; the companions have at least 0.08 (inner) and 0.37 (outer)',(.87,f(z['mass_1']),.006),(.08,f(z['mass_2_dark']),.006),(.37,f(z['mass_3_dark']),.006)); say('The period ratio of 7.23',(7.23,f(z['period_ratio']),.006)); say('gives a \\code{hill\\_ratio} of 0.73',(.73,f(V[STAR]['hill_ratio']),.005)); say('This star of magnitude $G=12.89$',(12.89,f(z['G']),.005)); say('182 pc away',(182,f(z['distance_pc']),.6))
c=[l for l in open(Rz+'rvtest_star.log') if ' all n ' in l][0]; w_=[float(v) for v in re.findall(r'-?\d+\.\d+',c)]; say('The outer orbit has $-0.96\\pm0.18$ and the inner one $+0.77\\pm0.38$',(-.96,w_[0],.001),(.18,abs(w_[1]),.001),(.77,w_[2],.001),(.38,abs(w_[3]),.001)); say('by 19.5 in $\\chi^2$',(19.5,w_[4],.01)); say('$2.0\\sigma$',(2.0,abs(w_[2]/w_[3]),.06))
c=open(Rz+'rvtest_star.log').read(); say('by 13.5 at least if any one visit is left out; the two halves of the data give 13.2 and 4.4',(13.5,float(re.search(r'D (\S+) to',c)[1]),.01),(13.2,float(re.search(r'first half.*D (\S+)',c)[1]),.01),(4.4,float(re.search(r'second half.*D (\S+)',c)[1]),.01))
c=open(Rz+'ck2_rvcontrol.log').read(); k=re.findall(r'\|D\| (\d+)-(\d+): n (\d+) right (\S+)',c); say('gave the right sign in 97 per cent of the cases, and one above 9 in all 247',(97,100*float(k[1][3]),.5),(247,sum(int(v[2]) for v in k[2:] if v[3]=='1.000'),0)); say('we took 46 triples',(46,int(re.search(r'controls (\d+)',c)[1]),0))
v=np.load(D+'ep/%s.npz'%STAR)['rv']; v=v[(v[:,3]>0)&np.isfinite(v[:,1])]; say('Gaia has 62 usable velocities with a typical error of 2.7',(62,len(v),0),(2.7,np.median(v[:,2]),.05))
c=open(Rz+'star_refit.log').read(); say('by 155 and the next best period is worse by 19',(155,float(re.search(r'gain over one (\S+)',c)[1]),.5),(19,min(float(v) for v in re.findall(r'below best (\S+)',c)),.5)); say('for 103 transits',(103,int(re.search(r'transits (\d+)',c)[1]),0))
LF=lambda p:[float(l.split()[2]) for l in open(D+p+'.out') if l.split()[1]!='0']; say('16 draws from the errors',(16,sum(surv('sA_174')),0),(0,surv('sA_174').count(False),0)); say('as do 10 draws',(10,sum(surv('sA_174lum')),0)); say('none of 16 survives',(0,sum(surv('sA_114')),0),(0,sum(surv('sA_fwd')),0)); say('22 to 1800 outer orbits, or 65 to 5300 years',(22,min(LF('sA_fwd')),1),(1800,max(LF('sA_fwd')),20),(65,min(LF('sA_fwd'))*1077.8/365.25,3),(5300,max(LF('sA_fwd'))*1077.8/365.25,60))
def first(tilt,p=('d5','ds')): u=[l.split() for q_ in p for l in open(D+'nb/%s.out'%q_) if l.startswith(STAR+':'+tilt)]; return sum(c[1]=='0' and float(c[10])>=.0055 for c in u),len(u)
say('(11 of 11, 0 of 11 and 0 of 8)',(11,first('B')[0],0),(11,first('B')[1],0),(0,first('A')[0],0),(11,first('A')[1],0),(0,first('F')[0],0),(8,first('F')[1],0)); say('two draws lived for a million outer orbits',(2,sum(l.startswith(STAR+':B') and l.split()[1]=='0' for l in open(D+'nb/top.out')),0),(1000000,float([l.split()[14] for l in open(D+'nb/top.in') if l.startswith(STAR+':B')][0]),0))
i172=.7**0+0; mfac=(1-.3*172/180)**1.5; say('at period ratios of 5.7 (2001)',(5.7,lim(f(z['e_out']),f(z['mass_3_dark'])/(f(z['mass_1'])+f(z['mass_2_dark'])))*mfac,.06))
bk=sorted(f(r['period_ratio']) for r in st if f(r['tilt_A_deg'])>90 and f(r['tilt_B_deg'])>90); say('It is the tightest of the eight triples of the strict sample that surely turn backwards; the next one has a ratio of 19',(8,len(bk),0),(7.23,bk[0],.01),(19,bk[1],.5))
say('which changes by about 0.1 km',(.1,abs(np.median(outer)),.05)); say('and 45 among those' if 'and 45 among those' in T else '45 among those from velocities',(45,sum(r['type'][:2]=='SB' for r in imp),0)); say('43 are among the 372 other astrometric solutions',(43,sum(r['type'][:2]=='Or' for r in imp),0),(372,len(MO)-int(val(NUM['NnStrict'])),0)); say('None of them is in the strict sample',(0,sum(V.get(r['source_id'],{}).get('strict_sample')=='true' and r['type'][:2]=='Or' for r in imp),0))
for i,t,a,b in(('6433585551688015360','$-0.03\\pm0.02$',-.03,.02),('3237675505981334272','$0.07\\pm0.05$',.07,.05)): say(t,(a,f(nr[i]['inner_velocity_factor']),.001),(b,f(nr[i]['inner_velocity_factor_error']),.001))
sg=lambda i:abs(f(nr[i]['inner_velocity_factor'])/f(nr[i]['inner_velocity_factor_error'])); rl={l.split()[0]:float(l.split('inner seen at')[1].split()[0]) for l in open(Rz+'ck2_rvwall.log') if 'inner seen at' in l}
say('1290885032501064192 (at $38\\sigma$), 4309207796949093632 (20), 1240775683417369856 (12), 1621877889757928064 (8) and 4549124189063300736 (5)',*[(a,rl[i],.6) for a,i in((38,'1290885032501064192'),(20,'4309207796949093632'),(12,'1240775683417369856'),(8,'1621877889757928064'),(5,'4549124189063300736'))])
y=nr['4549124189063300736']; k=[tuple(map(int,y[c].split('/'))) for c in('kept_first_tilt_A','kept_second_tilt_A')]; say('It survives in 26 of 43 runs',(26,k[0][0]+k[1][0],0),(43,k[0][1]+k[1][1],0)); say('at 0.79 of the limit with $\\eo=0.06$',(.79,f(y['ratio_over_MA01']),.006),(.06,f(y['e_out']),.005)); say('For 1183288920550744576, at 0.83, only the backward tilt of $159^\\circ$ survives',(.83,f(nr['1183288920550744576']['ratio_over_MA01']),.006),(159,f(nr['1183288920550744576']['tilt_B_deg']),.5))
c=open(Rz+'first_runs.log').read(); k=re.search(r'TILT CONTROL agree (\d+) disagree (\d+) both survive (\d+)',c); say('Of 22 such stars, four live with one tilt only (the right one in all four) and 18 with both',(22,int(k[1])+int(k[2])+int(k[3]),0),(4,int(k[1]),0),(0,int(k[2]),0),(18,int(k[3]),0))
b30=lambda lo,m:sum(m(x(r)) for r in st if (f(r['P_in_d'])<30)==lo)
say('Of the \\ElN{} strict stars below 30 days only the two false systems lie below the limit, and 6 between 1.00 and 1.26 of it; of the \\EhN{} above 30 days 14 and 30 do',(2,b30(1,lambda v:v<0),0),(6,b30(1,lambda v:0<=v<.1),0),(14,b30(0,lambda v:v<0),0),(30,b30(0,lambda v:0<=v<.1),0))
say('For a circular outer orbit the limit is about 5, for $\\eo=0.5$ about 21',(5,lim(0,.35),.3),(21,lim(.5,.35),.6)); say('with ratios of 1.6 to 2.1',(1.6,min(f(r['period_ratio']) for r in N[:4]),.05),(2.1,max(f(r['period_ratio']) for r in N[:4]),.05)) if 'with ratios of 1.6 to 2.1' in T else say('with period ratios below 2.2',(2.2,max(f(r['period_ratio']) for r in N[:4]),.1))
g0=rows(Rz+'star_source.csv')[0]; say('$\\alpha=144.5904^\\circ$, $\\delta=-31.1878^\\circ$',(144.5904,f(g0['ra']),.0001),(-31.1878,f(g0['dec']),.0001)); say("$\\alpha=9^{\\rm h}38^{\\rm m}21.7^{\\rm s}$, $\\delta=-31^\\circ11'16''$",(21.7,(f(g0['ra'])/15*3600)%60,.05),(16,(-f(g0['dec'])*3600)%60,.5)); say("(Gaia's published elements give 174 and 114.)",(174,f(z['tilt_B_deg']),.5),(114,f(z['tilt_A_deg']),.5))
ct=math.cos(math.radians(172)); ei_=f(z['e_in']); et=max(ei_,.5*(1-5/3*ct*ct if 1-5/3*ct*ct>0 else 0)); eo_=f(z['e_out']); q_=f(z['mass_3_dark'])/(f(z['mass_1'])+f(z['mass_2_dark'])); y_=2.4*((1+q_)/((1+et)*math.sqrt(1-eo_)))**.4*((1-.2*et+eo_)/8*(ct-1)+1)*(1+et)/(1-eo_); say('and 5.0 (2022)',(5.0,y_**1.5*(1+q_)**-.5,.06))
# part 3: rows of the two tables as printed
pr=[l.split('&') for l in open(H+'tex/tab_near.tex')]; m=0
for l,r in zip(pr,N):
    g=[z.strip().strip('$\\') for z in l]; o=[(g[0],r['source_id'])]; num=[(float(g[1]),f(r['G']),.051),(float(g[2]),f(r['P_in_d']),.051),(float(g[3]),f(r['P_out_d']),.051),(float(g[4]),f(r['e_out']),.0051),(float(g[5].split('\\pm')[0]),10**x(dict(period_ratio=r['period_ratio'],e_out=r['e_out'],mass_ratio_out=f(r['mass_3_dark'])/(f(r['mass_1'])+f(r['mass_2_dark'])))),.0062)]
    if g[0]!=r['source_id'] or any(abs(a-b)>t for a,b,t in num): bad.append('row '+r['source_id']); print('BAD row',g[0],num)
    else: m+=1
print('rows of the table of near systems that agree: %d of %d'%(m,len(N))); n+=len(N)
if len(pr)!=len(N): bad.append('length of the near table')
PV={r['date_0h_UT']:r for r in rows(H+'tables/predicted_velocities.csv')}; mon={'February':2,'March':3,'April':4,'May':5}; m=0
for l in open(H+'tex/tab_rv.tex'):
    g=[z.strip().strip('$\\') for z in l.split('&')]; dd,mm=g[0].split(); r=PV['2027-%02d-%02d'%(mon[mm],int(dd))]; a=[float(z) for z in g[1].split('\\pm')+g[2].split('\\pm')]; b=[f(r[k]) for k in('v_tilt172_kms','error_tilt172','v_tilt116_kms','error_tilt116')]; good=all(abs(p-c)<=.051 for p,c in zip(a,b)); m+=good; n+=1
    if not good: bad.append('velocity row '+g[0])
print('rows of the table of velocities that agree:',m)
# part 4: what is left
body=T.split('\\begin{abstract}')[1].split('\\section*{Data and programs}')[0]; body=re.sub(r'\\(cite\w*|citealt|ref|label|includegraphics|url|href|code|begin|end|setlength|input|rawinput|textwidth|noindent)(\[[^\]]*\])*(\{[^}]*\})?',' ',body); body=re.sub(r'(?<!\d)\d{13,19}(?!\d)',' ',body); body=body.replace('10\\,000','10000').replace('30\\,000','30000').replace('100\\,000','100000')
left=collections.Counter(re.findall(r'(?<![\w.])\d+(?:\.\d+)?',body)); src=open(os.path.abspath(__file__)).read(); known=set(re.findall(r'(?<![\w.])\d+(?:\.\d+)?',' '.join(re.findall(r"say\('((?:[^'\\]|\\.)*)'",src))))
QUOTED={'2001 2022 2026 2027 2016 2017.5 2008 2018 2024 4 15 1 22 23 7 3':'years and dates','4.68 0.1 0.6 1.8 0.3':'the formula of 2001','4.7 5 10':'line in earlier plots; ratios named by Tokovinin (2008)','0.94 0.06 0.92 0.04':'adopted edges: STATE of both programs','0.89 0.93 1.12 0.56 0.71 1.13 0.79 0.99 1000 100 10000 30000 100000 6000 20 25':'settings, bin limits, rounded values that are also macros','0.35 0.15 0.64 0.87':'settings of the figure and of the runs','6 30 50 90 180 60':'per cents, days, degrees','0.0015 1.25 5.5 2000 3000 1500 28 0.04 1 2':"Gaia's rules (papers 2612.02820, 2612.06171)",'8 5 3300 4000 63 0.15 2 3 4 10':'selection rules','91.3 89.2 114.3 174.0 5.3':'Fung, page of 22 December','399 492 24 19 37':'other lists','0.5 0.9 0.2 0.05':'bins','6.38 80.9 11.5 87.3 0.03 0.02 0.07 0.05':'periods and factors of two stars','2.2 200086 5306 482 152246 0.0':'names and limits','68 22':'band; count','12 18':'first tilt test','38 9 21.7 11 16 31':'coordinates','174 114':'tilts, checked above','0':'', '4.4 13.2 19.5 13.5':'velocities','300':'','25 21':''}
q=set(' '.join(QUOTED).split()); rest={k:v for k,v in left.items() if k not in known and k not in q}; print('numbers in the text that are neither checked nor on the list:',rest)
if rest: bad.append('unlisted numbers')
print('checked',n,'| wrong:',len(bad),bad)
