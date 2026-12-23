"""Reads the printed outputs of both programs (data/outputs) and the tables, writes data/results.csv, data/quasars_by_latitude.csv, tex/numbers.tex and the two tables of the paper. Every number of ours in the paper comes from here.
usage: [WORK=...] python make_numbers.py      (WORK only if the quasar sums are to be made again)"""
import os,sys,re,csv,math,glob,json
H=os.path.dirname(os.path.abspath(__file__)); O=H+'/../data/'; X=H+'/../tex/'; os.makedirs(X,exist_ok=True)
rd=lambda f:open(O+'outputs/'+f).read(); N=r'([+-]?\d+\.?\d*)'; g=lambda p,t:tuple(float(v) for v in re.search(p,t,re.S).groups())
fin,a,b,ex,af,gate,cc=(rd('program2_'+k+'.txt') for k in('fin','a2','b2','extra','after','gate','c2')); h1,e1,p5,z4,z3,t4,t3,mk,cf=(rd('program1_'+k+'.txt') for k in('h0','extras','with_5uas','cluster_zp_dr4','cluster_zp_dr3','ceph_vs_cluster_dr4','ceph_vs_cluster_dr3','mock','ceph_fit'))
R=[]; M={}
def row(prog,rel,key,lab,prior,sh,esh,Mv,eM,h,eh,m,em): R.append([prog,rel,key,lab,prior,sh,esh,Mv,eM,h,eh,m,em])
P=r'\s+M '+N+r' \+- '+N+r' \(scale '+N+r'\) shift\s+'+N+r' \+- '+N+r' \| H0 '+N+r' \+- '+N+r' \| Milky Way alone '+N+r' \+- '+N+r' \| chi2 '+N+r' \| M minus M of LMC \+ NGC 4258 '+N+r' \+- '+N
F={}
for key,start,lab,pr in (('giants5',r'\(i\) giants, 5 uas','cluster giants, systematic 5','+0.1 +- 5.1'),('giants3',r'\(i\) giants, 3 uas','cluster giants, systematic 3','+0.1 +- 3.1'),('giantsW5',r'\(i\) giants weighted, 5 uas','cluster giants weighted like the Cepheids, systematic 5','-1.1 +- 5.1'),('own5',r'\(ii\) own clusters, 5 uas','Cepheids against their clusters, systematic 5','-2.1 +- 5.9'),('prior10',r'\(iii\) 0 \+- 10','prior 0 +- 10, as Riess et al. (2021) did','0 +- 10'),('free','no prior','no prior','none'),('fixed0','fixed 0','no leftover shift allowed','0 fixed'),('fixed14',r'fixed \+14 \(pulsator paper\)','+14 assumed (Gaia pulsator paper)','14 fixed'),('fixed27',r'fixed \+27 \(Ding, good binaries\)','+26.7 assumed (Ding et al., good binaries)','26.7 fixed'),('fixed34',r'fixed \+34 \(Ding, good, G < 8\)','+34.3 assumed (Ding et al., good, G < 8)','34.3 fixed'),('fixed45',r'fixed \+45 \(Ding, all binaries\)','+45.0 assumed (Ding et al., all binaries)','45.0 fixed'),('dr3',r'DR3 as reference','DR3, prior 0 +- 10','0 +- 10')):
    v=g(r'\n'+start+P,fin); F[key]=v; row(2,'DR3' if key=='dr3' else 'DR4',key,lab,pr,v[3],v[4],v[0],v[1],v[5],v[6],v[7],v[8])
P1=r' +M '+N+r' \+- '+N+r' +shift +'+N+r' \+- '+N+r' +chi2 '+N+r'/(\d+) \| H0 all '+N+r' \+- '+N+r' +MW only '+N+r' \+- '+N; G={}
for key,start,lab,pr,rel in (('p1_dr3',r'DR3 route A \(public\)','DR3, prior 0 +- 10','0 +- 10','DR3'),('p1_prior10','A: shift free, 10 uas prior','prior 0 +- 10','0 +- 10','DR4'),('p1_giants3',r'B: shift from clusters \(PRIMARY\)','cluster giants, systematic 3 (its headline)','-1.1 +- 3.0','DR4'),('p1_cut','B, quality cut','the same, 41 stars with a good astrometric fit','-1.1 +- 3.0','DR4'),('p1_slope','B, slope -3.26, Z -.17','the same, slope and metallicity term of 2021','-1.1 +- 3.0','DR4'),('p1_metal',r'B, Z -.38 \(C-MetaLL XI\)','the same, metallicity term -0.38','-1.1 +- 3.0','DR4'),('p1_cluster','C: cluster parallaxes, faint stars','16 cluster Cepheids with cluster parallaxes','0 +- 3 (cluster stars faint)','DR4')):
    v=g(r'\n'+re.escape(start).replace(r'\\','\\') .replace(r'\\\(',r'\(') +P1 if False else r'\n'+(start if '\\' in start else re.escape(start))+P1,h1); G[key]=v; row(1,rel,key,lab,pr,v[2],v[3],v[0],v[1],v[6],v[7],v[8],v[9])
for key,w,s,lab in (('p1_giants5','giants',5,'cluster giants, systematic 5 (run after the opening)'),('p1_own3','own clusters',3,'Cepheids against their clusters, systematic 3'),('p1_own5','own clusters',5,'Cepheids against their clusters, systematic 5 (run after the opening)')):
    v=g(w+r' +systematic '+str(s)+r' uas: M '+N+r' shift '+N+r' \+- '+N+r' \| H0 all '+N+r' \+- '+N+r' \| Milky Way alone '+N+r' \+- '+N,p5); G[key]=v; row(1,'DR4',key,lab,'',v[1],v[2],v[0],'',v[3],v[4],v[5],v[6])
nm=g(r'ladder without the Milky Way: M '+N+r' \+- '+N+r' H0 '+N+r' \+- '+N,fin); row(2,'none','no_milky_way','LMC and NGC 4258 only','','','',nm[0],nm[1],nm[2],nm[3],'','')
row('published','DR3','riess2022','Riess et al. (2022), fit error (1.04 with their extra 0.3)','0 +- 10','','',-5.903,0.024,73.04,1.01,'','')
csv.writer(open(O+'results.csv','w',newline=''),lineterminator='\n').writerows([['program','gaia_release','key','treatment','shift_prior_uas','shift_uas','e_shift_uas','M_H_W','e_M','H0_three_anchors','e_H0','H0_milky_way_alone','e_H0_mw']]+R)
# star tests
T={}
T['giants4']=g(r'DR4 PRIMARY box +stars +(\d+) clusters +(\d+) shift +'+N+r'.*?\+- '+N,b); T['giants3']=g(r'DR3 PRIMARY box +stars +(\d+) clusters +(\d+) shift +'+N+r'.*?\+- '+N,b); T['giantsW']=g(r'DR4 PRIMARY weighted like the Cepheids +stars +(\d+) clusters +(\d+) shift +'+N+r'.*?\+- '+N,b)
for k,s in (('prim4','--- DR4 PRIMARY.*?PRIMARY MEAN'),('full4','--- DR4 FULL.*?FULL MEAN'),('prim3','--- DR3 PRIMARY.*?PRIMARY MEAN'),('full3','--- DR3 FULL.*?FULL MEAN'),('hst4','--- DR4 PRIMARY.*?HST stars only')): T[k]=g(s+r' +n +(\d+) mean +'+N+r' \+- +'+N+r' \(chi2 '+N+r', scale '+N,a)
T['mix4']=g(r'--- DR4 FULL.*?outlier mixture, prior 1 - Pmemb +n +(\d+) mean +'+N+r' \+- +'+N,a)
T['pubprim']=g(r'PRIMARY published table, same stars: '+N+r' \+- '+N,a); T['pubfull']=g(r'FULL published table, same stars: '+N+r' \+- '+N,a)
T['p1g4']=g(r'PRIMARY 6-10.8, 1.0-2.2 +delta +'+N+r' \+- '+N+r' uas.*?stars (\d+) in (\d+)',z4); T['p1g3']=g(r'PRIMARY 6-10.8, 1.0-2.2 +delta +'+N+r' \+- '+N+r' uas.*?stars (\d+) in (\d+)',z3); T['p1null']=g(r'C4 null.*?: '+N+r' \+- '+N,z4)
T['p1c4']=g(r'dr4 all: Cepheid minus cluster '+N+r' \+- '+N+r' uas +chi2 '+N+r' for (\d+)',t4); T['p1c3']=g(r'dr3 all: Cepheid minus cluster '+N+r' \+- '+N,t3)
T['anchor']=g(r'luminosity error: '+N+r' \+- '+N+r' uas, n (\d+)',ex); T['sameceph']=g(r'their own parallaxes: '+N+r' \+- '+N,ex); T['lmcshift']=g(r'shift demanded by the LMC \+ NGC 4258 luminosity \(put on the 2021 scale\): '+N+r' \+- '+N,fin)
T['bin9']=g(r'BP-RP 2.0-2.5 G 9-10 .*?shift +'+N+r'.*?\+- '+N,af); T['bin105']=g(r'BP-RP 2.0-2.5 G 10.5-11.0 .*?shift +'+N+r'.*?\+- '+N,af); T['yellow']=[g(r'BP-RP 1.0-1.6 G '+m+r' .*?shift +'+N,af)[0] for m in('6-8','8-9','9-10','10-10.5','10.5-11.0','11.0-11.5')]
T['near']=g(r'cluster parallaxes? mine - published: mean '+N,a) if 'cluster parallaxes mine' in a else g(r'PRIMARY cluster parallax mine - published: mean '+N,a); T['nearfull']=g(r'FULL cluster parallax mine - published: mean '+N,a)
T['plain']=g(r'PLAIN medians, primary box: corrected median '+N+r' \+- '+N+r', uncorrected '+N,e1)
# quasars
W=os.environ.get('WORK')
if W and '--quasars' in sys.argv:
    B={}; files=sorted(glob.glob(W+'/program2/g/qa_*.csv')); f=lambda s:float(s)
    done=set(); 
    for q in files:
        t=re.search(r'qa_(\d+)(?:_(\d))?',q); done.add((int(t[1]),t[2]))
        for r in csv.DictReader(open(q)):
            k=int(f(r['k'])); lo=max(z for z in(0,5,10,15,20,30,60) if z<=k); gb=int(f(r['gb'])); u=B.setdefault((lo,'below 18' if gb<18 else '18 to 19' if gb<19 else '19 to 20',r['cr']),[0,0,0,0])
            for i,c in enumerate(('n','sw','swp','sw2p2')): u[i]+=f(r[c])
    whole=sum(1 for k,s in done if s is None)+sum(all((k,str(i)) in done for i in range(4)) for k in {k for k,s in done if s})
    L=[]; hi=dict(zip((0,5,10,15,20,30,60),(5,10,15,20,30,60,90)))
    def line(lo,g_,cr,v): L.append([lo,hi[lo] if isinstance(lo,int) else '',g_,'yes' if cr=='true' else 'no',int(v[0]),round(1000*v[2]/v[1],2),round(1000*math.sqrt(v[3])/v[1],2)])
    add=lambda sel:[sum(v[i] for k,v in B.items() if sel(k)) for i in range(4)]
    for cr in('true','false'):
        for lo in hi:
            for g_ in('below 18','18 to 19','19 to 20','all below 20'):
                v=add(lambda k:k[0]==lo and k[2]==cr and (g_=='all below 20' or k[1]==g_))
                if v[0]>=20: line(lo,g_,cr,v)
    tot=[('all with |b| < 10',add(lambda k:k[2]=='true' and k[0]<10)),('all with |b| > 30',add(lambda k:k[2]=='true' and k[0]>=30))]
    with open(O+'quasars_by_latitude.csv','w',newline='') as fo:
        w=csv.writer(fo,lineterminator='\n'); w.writerow('abs_b_from,abs_b_to,G_range,in_gaia_crf4,number,mean_corrected_parallax_uas,error_uas'.split(',')); w.writerows(L); w.writerows([[t,'','all below 20','yes',int(v[0]),round(1000*v[2]/v[1],2),round(1000*math.sqrt(v[3])/v[1],2)] for t,v in tot])
    S=2**57; ids=[int(r['gaia_dr4_id'])//S for r in csv.DictReader(open(O+'cepheids_hst.csv'))]; ok={k for k,s in done if s is None}|{k for k in {k for k,s in done if s} if all((k,str(i)) in done for i in range(4))}
    json.dump(dict(pieces=whole,of=48,hst_cepheids_inside=sum(i in ok for i in ids),hst_cepheids=len(ids)),open(O+'quasars_coverage.json','w'))
if W and '--quasars' in sys.argv:
    sys.path.insert(0,H); import h0_from_tables as ht; v=add(lambda k:k[2]=='true' and k[0]<10); dq,eq=1000*v[2]/v[1],1000*math.sqrt(v[3])/v[1]; g0,e0=T['giants4'][2:]; m3=ht.fit(3,0.,10.); q=ht.fit(4,g0+dq,math.sqrt(e0**2+eq**2+25)); rw=-5.9034+q[0]-m3[0]; se=math.hypot(q[1],.01); aa,bb=ht.ladder(W+'/program1',rw,se),ht.ladder(W+'/program1',rw,se,True)
    open(O+'outputs/h0_with_quasar_shift.txt','w').write(f'giants {g0:+.1f} plus quasars {dq:+.2f}: H0 {aa[0]:.2f} +- {aa[1]:.2f} | Milky Way alone {bb[0]:.2f} +- {bb[1]:.2f}\n')
Q=list(csv.DictReader(open(O+'quasars_by_latitude.csv'))); cov=json.load(open(O+'quasars_coverage.json')); qq=lambda lo,g_='all below 20',c='yes':next(r for r in Q if r['abs_b_from']==str(lo) and r['G_range']==g_ and r['in_gaia_crf4']==c)
s=lambda x,n=1:(lambda q:q[1:] if float(q)==0 else q)(f'{x:+.{n}f}'); u=lambda x,n=1:f'{x:.{n}f}'
sg=lambda v,m,e,*o:(v-m)/math.sqrt(e*e+sum(t*t for t in o))
def m(k,v): assert re.fullmatch('[A-Za-z]+',k),k; assert k not in M,k; M[k]=str(v)
for key,nme in (('giants5','Head'),('giants3','Three'),('giantsW5','Wt'),('own5','Own'),('prior10','Pri'),('free','Free'),('fixed0','Zero'),('fixed14','Puls'),('fixed27','Good'),('fixed34','Gbr'),('fixed45','Allb'),('dr3','Old')):
    v=F[key]; m('H'+nme,u(v[5],2)); m('eH'+nme,u(v[6],2)); m('W'+nme,u(v[7],2)); m('eW'+nme,u(v[8],2)); m('s'+nme,s(v[3])); m('es'+nme,u(v[4])); m('c'+nme,u(v[9],0)); m('L'+nme,'-'+u(-v[0],3)); m('eL'+nme,u(v[1],3))
m('Hone',u(F['giants5'][5],1)); m('eHone',u(F['giants5'][6],1)); m('Wone',u(F['giants5'][7],1)); m('eWone',u(F['giants5'][8],1)); m('Hlow',u(F['free'][5],1)); m('Hhigh',u(F['fixed0'][5],1)); m('Wlow',u(F['free'][7],1)); m('Whigh',u(F['fixed0'][7],1)); m('PulsOne',u(F['fixed14'][5],1)); m('GoodOne',u(F['fixed27'][5],1)); m('AllbOne',u(F['fixed45'][5],1)); m('GbrOne',u(F['fixed34'][5],1))
m('scaleHead',u(F['giants5'][2],2)); m('dMan','-'+u(-F['giants5'][10],3)); m('edMan',u(F['giants5'][11],3)); m('HnoMW',u(nm[2],2)); m('eHnoMW',u(nm[3],2))
for key,nme in (('p1_dr3','PaOld'),('p1_prior10','PaPri'),('p1_giants3','PaThree'),('p1_cut','PaCut'),('p1_slope','PaSl'),('p1_metal','PaMe'),('p1_cluster','PaCl')):
    v=G[key]; m('H'+nme,u(v[6],2)); m('eH'+nme,u(v[7],2)); m('W'+nme,u(v[8],2)); m('eW'+nme,u(v[9],2)); m('s'+nme,s(v[2])); m('es'+nme,u(v[3]))
for key,nme in (('p1_giants5','PaFive'),('p1_own3','PaOwnT'),('p1_own5','PaOwnF')):
    v=G[key]; m('H'+nme,u(v[3],2)); m('eH'+nme,u(v[4],2)); m('W'+nme,u(v[5],2)); m('eW'+nme,u(v[6],2)); m('s'+nme,s(v[1])); m('es'+nme,u(v[2]))
m('dProgH',u(G['p1_giants3'][6]-F['giants5'][5],2)); m('dProgW',u(G['p1_giants3'][8]-F['giants5'][7],2)); m('dSameH',u(G['p1_giants3'][6]-F['giants3'][5],2)); m('dSameW',u(G['p1_giants3'][8]-F['giants3'][7],2)); m('dFiveH',u(G['p1_giants5'][3]-F['giants5'][5],2)); m('dFiveW',u(G['p1_giants5'][5]-F['giants5'][7],2))
d=lambda k,i:s(F[k][i]-F['dr3'][i],2); m('dHeadH',d('giants5',5)); m('dHeadW',d('giants5',7)); m('dPriH',d('prior10',5)); m('dPriW',d('prior10',7)); m('dPaH',s(G['p1_giants3'][6]-G['p1_dr3'][6],2)); m('dPaW',s(G['p1_giants3'][8]-G['p1_dr3'][8],2))
pl=lambda h,e,x:(h-67.4)/math.sqrt(e*e+x*x+.25); m('tens',u(pl(F['giants5'][5],F['giants5'][6],.3))); m('tensOld',u(pl(73.04,1.04,0))); m('tensPuls',u(pl(F['fixed14'][5],F['fixed14'][6],.3))); m('tensGood',u(pl(F['fixed27'][5],F['fixed27'][6],.3))); m('tensAllb',u(pl(F['fixed45'][5],F['fixed45'][6],.3)))
for k,nme in (('giants4','Gi'),('giants3','GiOld'),('giantsW','GiW')): v=T[k]; m('n'+nme,int(v[0])); m('k'+nme,int(v[1])); m('t'+nme,s(v[2])); m('et'+nme,u(v[3]))
for k,nme in (('prim4','Pr'),('full4','Fu'),('prim3','PrOld'),('full3','FuOld'),('hst4','Hst')): v=T[k]; m('n'+nme,int(v[0])); m('t'+nme,s(v[1])); m('et'+nme,u(v[2])); m('x'+nme,u(v[3],0)); m('q'+nme,u(v[4],2))
m('tMix',s(T['mix4'][1])); m('etMix',u(T['mix4'][2])); m('tPubPr',s(T['pubprim'][0])); m('etPubPr',u(T['pubprim'][1])); m('tPubFu',s(T['pubfull'][0])); m('etPubFu',u(T['pubfull'][1]))
m('tPaG',s(T['p1g4'][0])); m('etPaG',u(T['p1g4'][1])); m('nPaG',int(T['p1g4'][2])); m('kPaG',int(T['p1g4'][3])); m('tPaGOld',s(T['p1g3'][0])); m('etPaGOld',u(T['p1g3'][1])); m('tNull',s(T['p1null'][0])); m('etNull',u(T['p1null'][1])); m('tPaC',s(T['p1c4'][0])); m('etPaC',u(T['p1c4'][1])); m('xPaC',u(T['p1c4'][2],0)); m('nPaC',int(T['p1c4'][3])); m('tPaCOld',s(T['p1c3'][0])); m('etPaCOld',u(T['p1c3'][1])); m('tRaw',s(T['plain'][2])); m('tPlain',s(T['plain'][0])); m('etPlain',u(T['plain'][1]))
m('tAnc',s(T['anchor'][0])); m('etAnc',u(T['anchor'][1])); m('nAnc',int(T['anchor'][2])); m('tLmc',s(T['lmcshift'][0])); m('etLmc',u(T['lmcshift'][1])); m('redNine',s(T['bin9'][0])); m('eredNine',u(T['bin9'][1])); m('redTen',s(T['bin105'][0])); m('eredTen',u(T['bin105'][1])); m('step',u(T['bin9'][0]-T['bin105'][0],0)); m('estep',u(math.hypot(T['bin9'][1],T['bin105'][1]),0)); m('yelLo',s(min(T['yellow']),0)); m('yelHi',s(max(T['yellow']),0)); m('ctrlCl',s(T['near'][0])); m('ctrlClF',s(T['nearfull'][0]))
G4,GW,PR,FU,AN=T['giants4'][2:],T['giantsW'][2:],T['prim4'][1:3],T['full4'][1:3],T['anchor'][:2]; FR=(F['free'][3],F['free'][4]); LM=T['lmcshift']
m('zGi',u(sg(14,*G4,5))); m('zGiW',u(sg(14,*GW,5))); m('zPr',u(sg(14,*PR,5))); m('zFu',u(sg(14,*FU,5))); m('zAnc',u(sg(14,*AN)))
for nme,v,e in (('Good',26.67,9.90),('Allb',45.05,6.78)): m('z'+nme+'Gi',u(sg(v,*G4,5,e))); m('z'+nme+'Pr',u(sg(v,*PR,5,e))); m('z'+nme+'Anc',u(sg(v,*AN,e))); m('z'+nme+'Fr',u(sg(v,*FR,e)))
q1,q2,q3=qq('all with |b| < 10'),qq('all with |b| > 30'),qq(0); th=lambda n:f'{int(n):,}'.replace(',','\\,'); fl=lambda r,k:float(r[k])
A_,E_='mean_corrected_parallax_uas','error_uas'
for nme,r in (('Ql',q1),('Qh',q2),('Qp',q3)): m('t'+nme,s(fl(r,A_))); m('et'+nme,u(fl(r,E_))); m('n'+nme,th(r['number']))
m('zQl',u(sg(14,fl(q1,A_),fl(q1,E_),5))); m('zQp',u(sg(14,fl(q3,A_),fl(q3,E_),5))); r=qq(0,c='no'); r2=qq(5,c='no'); m('tQn',s(min(fl(r,A_),fl(r2,A_)),0)); m('tQm',s(max(fl(r,A_),fl(r2,A_)),0)); m('qPieces',cov['pieces']); m('qCep',cov['hst_cepheids_inside'])
C=list(csv.DictReader(open(O+'cepheids_hst.csv'))); m('nCep',len(C)); med=lambda k:sorted(float(r[k]) for r in C)[len(C)//2]; m('eMedNew',u(med('e_plx_dr4_uas'))); m('eMedOld',u(med('e_plx_dr3_uas'))); m('nBright',sum(float(r['G'])<8 for r in C)); D=list(csv.DictReader(open(O+'gaia_source_differs.csv'))); m('nTrap',len(D)); m('nTrapNo',sum(r['plx_gaia_source_uas']=='' for r in D)); m('nTrapUsed',sum(r['used_in_fit']=='yes' for r in D)); dl=next(r for r in D if r['name']=='DL CAS'); m('dlA',u(float(dl['plx_ordinary_uas']),0)); m('dlB',u(float(dl['plx_gaia_source_uas']),0))
gg=g(r'gof < 5 +n (\d+) change of M '+N+r' mmag \(error \d+\), change of shift '+N+r', chi2/dof '+N,fin); m('nGof',int(gg[0])); m('mGof',s(gg[1],0)); m('sGof',s(gg[2])); m('xGof',u(gg[3],2)); m('xBad',u(g(r'half with the higher gof.*?chi2/dof '+N,fin)[0],2)); m('biasNew',s(med('bias_dr4_uas'),0)); m('biasOld',s(med('bias_dr3_uas'),0))
c2=g(r'CONTROL DR3 as in 2021.*?M '+N+r' \+- '+N+r' shift '+N+r' \+- '+N,cc); m('ctlM','-'+u(-c2[0],3)); m('ectlM',u(c2[1],3)); m('ctlS',s(c2[2])); m('ectlS',u(c2[3])); c1=g(r'R21 b=-3.26 Z=-.17 +M '+N+r' \+- '+N+r' +shift '+N+r' \+- '+N,cf); m('ctlaM','-'+u(-c1[0],3)); m('ctlaS',s(c1[2])); m('ectlaS',u(c1[3])); mw=g(r'matrices as published H0 '+N+r' \+- '+N,cc); m('ctlH',u(mw[0],2)); m('ectlH',u(mw[1],2)); mo=re.findall(r'true +14.*?mean ([\d.]+) \(new',mk); m('mockLo',u(min(map(float,mo)))); m('mockHi',u(max(map(float,mo)))); m('uncorr',s(T['plain'][2]))
hq=g(r'H0 '+N+r' \+- '+N+r' \| Milky Way alone '+N,rd('h0_with_quasar_shift.txt')); m('HQ',u(hq[0],2)); m('WQ',u(hq[2],2)); m('hidden','+7.87'); L4=[r for r in csv.DictReader(open(O+'cepheids_in_clusters.csv'))]; m('kPr',len({r['cluster'] for r in L4 if r['sample']=='primary'})); m('kFu',len({r['cluster'] for r in L4 if r['sample']!='no'})); m('nDrop',sum(r['sample']=='full only' for r in L4))
with open(X+'numbers.tex','w') as fo: [fo.write('\\newcommand{\\'+'N'+k+'}{'+('\\ensuremath{'+v+'}' if v[0] in '+-' else v)+'}\n') for k,v in M.items()]
# tables of the paper
pm=lambda x,e,n:f'${x:.{n}f}\\pm{e:.{n}f}$'; sm=lambda x,e:f'${x:+.1f}\\pm{e:.1f}$' if e else (f'${x:+.1f}$ (fixed)' if x else '0 (fixed)')
def tr(key,lab,bold=False):
    r=next(r for r in R if r[2]==key); c=[lab,sm(r[5],r[6]) if r[5]!='' else '--',pm(r[9],r[10],2),pm(r[11],r[12],2) if r[11]!='' else '--']; return ' & '.join(('\\textbf{'+x+'}' if bold and i in(0,) else x) for i,x in enumerate(c))+'\\\\\n'
with open(X+'tab_h0.tex','w') as fo:
    h=lambda t:fo.write('\\multicolumn{4}{l}{\\textit{'+t+'}}\\\\\n')
    h('Second program, DR4'); [fo.write(tr(*x)) for x in (('giants5','shift from cluster giants, 5 \\uas{} (quoted result)',True),('giantsW5','the same, giants weighted like the Cepheids'),('own5','shift from Cepheids against their clusters, 5 \\uas'),('giants3','shift from cluster giants, 3 \\uas'),('prior10','prior $0\\pm10$ \\uas, as for DR3 in 2021'),('free','no prior: shift free'),('fixed0','no leftover shift allowed'))]
    fo.write('\\addlinespace\n'); h('First program, DR4'); [fo.write(tr(*x)) for x in (('p1_giants3','shift from cluster giants, 3 \\uas{} (its headline)'),('p1_giants5','the same with 5 \\uas{} (run after the opening)'),('p1_own3','shift from Cepheids against their clusters, 3 \\uas'),('p1_prior10','prior $0\\pm10$ \\uas'),('p1_cluster','16 cluster Cepheids with cluster parallaxes'))]
    fo.write('\\addlinespace\n'); h('For comparison'); [fo.write(tr(*x)) for x in (('dr3','DR3, second program, prior $0\\pm10$ \\uas'),('p1_dr3','DR3, first program, prior $0\\pm10$ \\uas'),('riess2022','DR3, published \\citep{Riess2022}'),('no_milky_way','LMC and NGC 4258 only, no Milky Way'))]
    fo.write('\\addlinespace\n'); h('If a leftover shift claimed elsewhere held for the Cepheids (second program)'); [fo.write(tr(*x)) for x in (('fixed14','$+14$: \\citet{Clementini2026}'),('fixed27','$+26.7$: \\citet{Ding2026}, 40 good binaries'),('fixed34','$+34.3$: the same, $G<8$'),('fixed45','$+45.0$: the same, all 138 binaries'))]
print('macros',len(M),'results',len(R)); json.dump(M,open(O+'numbers.json','w'),indent=0)
