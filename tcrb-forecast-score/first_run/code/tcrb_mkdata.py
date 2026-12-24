"""T CrB forecasts: eruption dates (decimal years) with 'prev' marking clean intervals. Sources in 'src'."""
import json,os,datetime as dt
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/data/'
jd=lambda j: round(2000+(j-2451544.5)/365.25,3)
def ymd(y,m,d): a=dt.date(y,1,1); return round(y+((dt.date(y,m,int(d))-a).days+d%1)/(dt.date(y+1,1,1)-a).days,3)
def star(ts,clean,src,found=None,**k): # clean: list of booleans, is the interval ending at eruption i clean
    e=[]
    for i,t in enumerate(ts): e.append(dict(t=t,prev=ts[i-1] if i and clean[i] else None,found=(found or {}).get(i,0)))
    return dict(eruptions=e,last=ts[-1],src=src,**k)
D={}
t=[jd(x) for x in (2411547,2415880,2422425,2431418,2439506)]+[ymd(2011,4,14.3)]; D['T Pyx']=star(t,[0,1,1,1,1,1],'0912.4426 T2; 1109.0065')
t=[jd(x) for x in (2414442,2417577,2427297,2431786,2436399,2439791,2446094,2453779)]+[ymd(2021,8,8.5)]; D['RS Oph']=star(t,[0]+[1]*8,'0912.4426 T2; 2207.02921 (2021)')
t=[jd(x) for x in (2401646,2417343,2421294,2428342,2431605,2440257,2444048,2446929,2451235)]+[2010.077,2022.43]; D['U Sco']=star(t,[0,0,1,0,1,0,1,1,1,1,1],'0912.4426 T2 and T21 (N>1 intervals not clean); 1004.2842; 2206.14231 abstract (2022.4)')
D['V3890 Sgr']=star([jd(2437818),jd(2448009),ymd(2019,8,27.9)],[0,1,1],'0912.4426 T2; 2010.01001')
D['V745 Sco']=star([jd(2428664),jd(2447738),ymd(2014,2,6.7)],[0,0,1],'0912.4426 T2; 1412.2088')
D['T CrB']=star([jd(2402735),jd(2431860)],[0,1],'0912.4426 T2',old={'1787_1866':78.39,'1217_1787':570.08},old_src='2607.15245 section 3.1: 78.39 and 7 x 81.44')
a=[(2008,12,25),(2009,12,2),(2010,11,19),(2011,10,22.5),(2012,10,18.7),(2013,11,26.95),(2014,10,2.69),(2015,8,28.28),(2016,12,12.32),(2017,12,31.58),(2018,11,6.67),(2019,11,6.6),(2020,10,30.49),(2021,11,14.17),(2022,12,2.5),(2023,12,5.28),(2024,12,12.99),(2025,11,29.88)]
D['M31N2008-12a']=star([ymd(*x) for x in a],[0]+[1]*17,'2610.33844 eruption table',found={2:2015.6})
a=[(2012,1,11),(2014,6,18.46),(2017,1,31),(2019,9,22),(2022,3,5.59),(2024,8,6.85)]
D['M31N2017-01e']=star([ymd(*x) for x in a],[0]+[1]*5,'2211.06834; 2410.07105',found={1:2024.7})
a=[(1968,12,16),(1990,2,14),(2002,10,10),(2010,11,21),(2016,1,21),(2020,5,7),(2024,8,1.5)]
D['LMC1968-12a']=star([ymd(*x) for x in a],[0,0,0,0,1,1,1],'2510.11231; 1909.03281')
json.dump(D,open(H+'eruptions.json','w'),indent=1)
for k,v in D.items(): print(k,[x['t'] for x in v['eruptions']],'clean',[round(x['t']-x['prev'],2) for x in v['eruptions'] if x['prev']])
