"""Writes tables/forecasts.csv: every printed forecast found, with its place in print, how it was read and what came of it.
Numbers 1 to 38 are the first list (first_run/data/forecasts.csv); everything from 39 on was added after the first run.
   python programs/make_forecast_table.py"""
import csv,os,datetime as dt
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
F='number star case method printed form centre error from to issued came read source identifier list remark'.split(); R=[]
def yr(y,m,d): a=dt.date(y,1,1); return round(y+(dt.date(y,m,d)-a).days/((dt.date(y+1,1,1)-a).days),3)
def add(n,star,case,method,printed,form,c,e,a,b,issued,came,read,source,ident,lst='first list',remark=''): R.append([n,star,case,method,printed,form,c,e,a,b,issued,came,read,source,ident,lst,remark])
L='added later'; T='T CrB'; N='T CrB next'; full='full text'; ab='abstract'
lc='light curve (bright state, dip, shifted 1946 curve)'; iv='intervals'; ob='whole number of orbits'; ma='mass collected since the last eruption'; se='several studies quoted'
S10='Schaefer 2010, ApJS 187, 275'; s10='10.1088/0067-0049/187/2/275'
add(1,T,N,iv,'2026 or 2027','range','','',2026.0,2028.0,1946.3,'','quoted in Shears 2024, abstract','N. F. H. Knight and W. M. Lindley, letters of 1946; Shears 2024, RNAAS 8, 157','10.3847/2515-5172/ad566b')
add(2,T,N,iv,'2026','date',2026.0,'','','',2009.95,'',full,S10+', Table 21',s10,remark='a year without an error; the year ends on 31 December 2026')
add(3,T,N,lc,'2023.6 +- 1.0','error',2023.6,1.0,'','',2019.45,'','title, quoted in Luna et al. 2020 and Sello 2026','Schaefer 2019, AAS Meeting 234, abstract 122.07','BAAS 51(4)')
add(4,T,N,iv,'2026 +- 3','error',2026.0,3.0,'','',2020.73,'',full,'Luna et al. 2020, ApJL 902, L14','10.3847/2041-8213/abbb2c')
add(5,T,N,lc,'within 3 to 6 years','range','','',2023.73,2026.73,2020.73,'',full,'Luna et al. 2020, ApJL 902, L14','10.3847/2041-8213/abbb2c')
add(6,T,N,lc,'2025.5 +- 1.3, from 2024.2 to 2026.8','range','','',2024.2,2026.8,2023.18,'',full,'Schaefer 2023, MNRAS 524, 3146','10.1093/mnras/stad735',remark='counted as date with error in the first run; the paper gives it as a range, corrected later')
add(7,T,N,lc,'2024.4 +- 0.3','error',2024.4,0.3,'','',2023.5,'','quoted in Merc et al. 2025 and Pei et al. 2025','Schaefer et al. 2023, ATel 16107','ATel 16107')
add(8,T,N,lc,'January 2024','date',2024.04,'','','',2023.63,'',full,'Maslennikova et al. 2023, Astronomy Letters 49, 501','10.1134/S1063773723090037')
add(9,T,N,lc,'2024.9','date',2024.9,'','','',2024.37,'',full,'Toala et al. 2024, MNRAS 532, 1421','10.1093/mnras/stae1579')
add(10,T,N,ob,'27 March 2025, 10 November 2025, or later; the list goes on with 25 June 2026, 8 February 2027, 23 September 2027','list of dates',2025.236,0.022,'','',2024.83,'','abstract; list and +-8 days from Table 2 of Sello 2026','Schneider 2024, RNAAS 8, 272','10.3847/2515-5172/ad8bba',remark='the abstract prints no error')
add(11,T,N,se,'2025 or 2026','range','','',2025.0,2027.0,2025.12,'',full,'Starrfield et al. 2025, ApJ 982, 89','10.3847/1538-4357/adb8ed',remark='quotes other studies')
add(12,T,N,iv,'2026, scatter about 10 years','scatter, no forecast',2026.0,10.0,'','',2026.06,'',full,'Luna et al. 2026, A&A 707, A102','10.1051/0004-6361/202557435',remark='the paper: the data do not allow a reliable prediction; counted in the first run, taken out later')
add(13,T,N,iv,'26 February 2027 (2027.1545 +- 0.09)','error',2027.1545,0.09,'','',2026.51,'',full,'Sello 2026, arXiv:2607.05200','arXiv:2607.05200')
add(14,T,N,iv,'mean interval 79.86, scatter 1.53 years','scatter, no forecast',2025.967,1.53,'','',2026.53,'',full,'Pei et al. 2026a, MNRAS 550, stag1361','10.1093/mnras/stag1361',remark='the paper: no physical prediction probabilities; the date is our sum; counted in the first run, taken out later')
add(15,T,N,iv,'80 +- 12 years','scatter, no forecast',2026.1,12.0,'','',2026.68,'',full,'Aydi et al. 2026, MNRAS 553, stag1929','10.1093/mnras/stag1929',remark='the paper: not a formal measurement uncertainty; counted in the first run, taken out later')
add(16,T,N,iv,'late February to late May 2027, most likely 5 March','range','','',2027.15,2027.41,2026.82,'',ab,'Binder and Graun 2026, RNAAS 10, 306','10.3847/2515-5172/aeb886')
add(17,T,N,lc,'January 2027, within January to August 2027 (upper bound November 2027)','range','','',2027.0,2027.67,2026.89,'','description of the deposit','Kamaya and Endo 2026, Zenodo','10.5281/zenodo.24432611',remark='deposit without review')
add(18,T,N,'own theory','December 2029 to February 2031','range','','',2029.92,2031.12,2026.5,'','description of the deposit','Liu 2026, Zenodo','10.5281/zenodo.21058686',remark='deposit without review')
U='U Sco'
add(19,U,'U Sco 2010',ma,'2009.3 +- 1.0','error',2009.3,1.0,'','',2004.95,2010.077,'quoted in Schaefer 2010 and Schaefer et al. 2010','Schaefer 2005, ApJ 621, L53','10.1086/429145')
add(20,U,'U Sco 2022',iv,'2020 +- 2','error',2020.0,2.0,'','',2010.29,2022.43,full,'Schaefer et al. 2010, AJ 140, 925','10.1088/0004-6256/140/4/925',remark='with a missed eruption in 2016.78 (Schaefer 2022) this forecast belongs to that eruption')
add(21,U,'U Sco 2022',ma,'2020.0 +- 0.7','error',2020.0,0.7,'','',2019.45,2022.43,'title, quoted in Sello 2026','Schaefer 2019, AAS Meeting 234, abstract 122.07','BAAS 51(4)')
add(22,'T Pyx','T Pyx 2011',ma,'2052 +- 3','error',2052.0,3.0,'','',2004.95,2011.283,'quoted in Schaefer 2010 and Schaefer et al. 2013','Schaefer 2005, ApJ 621, L53','10.1086/429145',remark='printed on condition of steady accretion; replaced before 2011 by a much later date')
add(23,'T Pyx','T Pyx 2011',ma,'2025','date',2025.0,'','','',2008.9,2011.283,'quoted in Schaefer 2010','Selvelli et al. 2008, A&A 492, 787','10.1051/0004-6361:200810678')
add(24,'T Pyx','T Pyx 2011',ma,'a thousand to a million years from now','range','','',3009.0,1000000.0,2009.95,2011.283,full,S10+', Table 21',s10)
RS='RS Oph'
add(25,RS,'RS Oph 2021',iv,'2015','date',2015.0,'','','',2009.0,2021.601,'quoted in Schaefer 2010','van Loon 2009, ASP Conference Series 401, 90','')
add(26,RS,'RS Oph 2021',iv,'2021','date',2021.0,'','','',2009.95,2021.601,full,S10+', Table 21',s10)
add(27,RS,'RS Oph 2021',iv,'2021 +- 6','error',2021.0,6.0,'','',2019.45,2021.601,'title, quoted in Sello 2026','Schaefer 2019, AAS Meeting 234, abstract 122.07','BAAS 51(4)')
for n,s,c,came,case in ((28,'IM Nor',2084,'','next'),(29,'CI Aql',2024,'','next'),(30,'V2487 Oph',2016,'','next'),(31,'V394 CrA',2017,'','next'),(32,'V745 Sco',2010,2014.101,'2014'),(33,'V3890 Sgr',2015,2019.655,'2019')): add(n,s,s+' '+case,iv,str(c),'date',float(c),'','','',2009.95,came,full,S10+', Table 21',s10)
M='M31N 2008-12a'; m='M31N 2017-01e'
add(34,M,M+' 2015',iv,'autumn 2015','words','','','','',2015.31,2015.656,full,'Henze et al. 2015a, A&A 580, A46','10.1051/0004-6361/201526028',remark='counted as October to December 2015 in the first run; the paper prints only the season')
add(35,M,M+' 2015',iv,'late September 2015, 1 sigma early September to mid-October','error',2015.737,0.055,'','',2015.645,2015.656,full,'Henze et al. 2015b, A&A 582, L8','10.1051/0004-6361/201527168')
D='Darnley et al. 2016, ApJ 833, 149, Table 9'; di='10.3847/1538-4357/833/2/149'
came={2016:2016.946,2017:2017.999,2018:2018.848,2019:2019.848,2020:2020.829}
T9=[('2016-b',(2016,9,16),(2016,8,21),(2016,10,13)),('2017-a',(2017,3,14),(2017,2,15),(2017,4,10)),('2017-b',(2017,9,7),(2017,8,11),(2017,10,4)),('2018-a',(2018,3,2),(2018,2,3),(2018,3,29)),('2018-b',(2018,8,26),(2018,7,30),(2018,9,22)),('2019-a',(2019,2,19),(2019,1,23),(2019,3,18)),('2019-b',(2019,8,15),(2019,7,19),(2019,9,11)),('2020-a',(2020,2,7),(2020,1,11),(2020,3,6)),('2020-b',(2020,8,2),(2020,7,6),(2020,8,30))]
f=lambda t:'%d %s %d'%(t[2],'January February March April May June July August September October November December'.split()[t[1]-1],t[0]); o=lambda t:dt.date(*t).toordinal(); k=39
for n,c,a,b in T9:
    s=round((o(b)-o(a))/2/365.25,4); second=n.endswith('b'); y=c[0]
    add(36 if n=='2016-b' else k,M,M+' %d%s'%(y,'' if second else ' first half'),iv,'%s (%s to %s, 1 sigma)'%(f(c),f(a),f(b)),'error',yr(*c),s,'','',2016.57,came[y] if second else '',full,D,di,'first list' if n=='2016-b' else L,'first run used mid-September +- one month; corrected later to the date of the table' if n=='2016-b' else ('' if second else 'no eruption seen; the galaxy stands near the Sun in spring; not counted')); k+=n!='2016-b'
add(37,m,m+' 2024',iv,'1 October 2024, plus or minus about 3 weeks','error',2024.749,0.0575,'','',2022.87,2024.598,full,'Shafter et al. 2022, RNAAS 6, 241','10.3847/2515-5172/aca2a6')
add(38,m,m+' next',iv,'March 2027, give or take about a month','error',2027.2,0.085,'','',2024.77,'',full,'Shafter et al. 2024, RNAAS 8, 256','10.3847/2515-5172/ad84d5')
assert k==47
for i,(w,src,idn,rd) in enumerate((('end of 2014','Darnley et al. 2014, A&A 563, L9','10.1051/0004-6361/201423411',ab),('late in 2014','Henze et al. 2014, A&A 563, L8','10.1051/0004-6361/201423410',full),('end of 2014','Tang et al. 2014, ApJ 786, 61','10.1088/0004-637X/786/1/61','abstract; date quoted in Darnley et al. 2015'))): add(47+i,M,M+' 2014',iv,w,'words','','','','',2014.03,2014.753,rd,src,idn,L,'words only; the eruption came on 2 October 2014 while a search was running')
add(50,T,N,lc,'2026, put as a question','range','','',2026.0,2027.0,2016.0,'',full,'Munari et al. 2016, New Astronomy 47, 7','10.1016/j.newast.2016.01.002',L)
add(51,T,N,se,'between 2024 and 2026','range','','',2024.0,2027.0,2024.92,'',ab,'Shara et al. 2024, ApJL 977, L48','10.3847/2041-8213/ad991e',L)
add(52,T,N,se,'2025','range','','',2025.0,2026.0,2025.16,'',ab,'Hinkle et al. 2025, ApJ 983, 76','10.3847/1538-4357/adbe63',L)
add(53,T,N,se,'2025 +- 2 years','range','','',2023.0,2027.0,2026.26,'',full,'Baptista et al. 2026, arXiv:2604.02708','arXiv:2604.02708',L,'quotes other studies')
add(54,T,N,lc,'around December 2026 plausible, uncertain by at least several months','words','','','','',2026.53,'',full,'Pei et al. 2026a, MNRAS 550, stag1361','10.1093/mnras/stag1361',L,'if the decline of 2026 is the true dip')
add(55,T,N,ma,'not before about May 2029','words','','','','',2026.53,'',full,'Pei et al. 2026a, MNRAS 550, stag1361','10.1093/mnras/stag1361',L,'if the star stays fainter than in 2014 to 2023')
R.sort(key=lambda r:r[0]); assert [r[0] for r in R]==list(range(1,56))
w=csv.writer(open('tables/forecasts.csv','w',newline='')); w.writerow(F); w.writerows(R)
print('RESULT',len(R),'forecasts,',sum(r[15]==L for r in R),'added later,',len({r[1] for r in R}),'stars,',sum(r[1]==T for r in R),'for T CrB')
