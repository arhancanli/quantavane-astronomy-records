"""Expected finds and chances for every reach of this check and of the lane, law as the forecast sums it (H_r 5 to 23) and as in the paper (to 25). Milky Way and follow-up losses. argv: the folder of this release"""
import sys,json,numpy as np; B=sys.argv[1]; O=B+'/separate_check/data/'; W=B+'/third_program/data/'; sys.path.insert(0,B+'/separate_check/code'); import c4_recur as R, c4_laws as L
ne,nd=R.ne,R.nd; HI=np.array([12,14,16,17,18,19,20,21,22.1,23,24,25]); rr=json.load(open(O+'reach_recur.json')); F=rr['F']; z=np.load(O+'recur.npz'); lt=np.load(O+'lane_tables.npz'); d=json.load(open(W+'final.json')); MAIN=np.array(d['main']['R']); POST=8.92
def mono(a):
    a=a.reshape(R.nv,R.no).copy()
    for v in range(R.nv-2,-1,-1): a[v]=np.maximum(a[v],a[v+1])
    return a.ravel()
TAB=dict(known=(z['a'],z['g'],z['d'],F['fast']),lane_fast=tuple(lt['fast_19-22_%d'%i] for i in range(3))+(1.,)); TAB['lane_fast']=(mono(TAB['lane_fast'][0]),)+TAB['lane_fast'][1:]
gp=np.radians([192.85948,27.12825]); cut={k:[[],[],[],[]] for k in TAB}; sh={}
for H in HI:
    q=np.load(W+'i_%g.npz'%H); J=q['J'].astype(int); X=q['X'].astype(float); C=q['C'].astype(int); ra,de=np.radians(X[:,2]),np.radians(X[:,3]); b=np.degrees(np.arcsin(np.clip(np.sin(de)*np.sin(gp[1])+np.cos(de)*np.cos(gp[1])*np.cos(ra-gp[0]),-1,1)))
    slow=X[:,1]<.25
    for k,(a,g,dd,f) in TAB.items():
        x=f*float(q['st'])*a[C//(ne*nd)]*g[C//nd%ne]*dd[C%nd]; 
        for i,m in enumerate((1.,np.where(np.abs(b)<10,.3,1.),np.where(slow,0.,1.),np.where(np.abs(b)<10,.3,1.)*np.where(slow,.3,1.))): t=np.zeros(int(q['n'])); np.add.at(t,J,x*m); cut[k][i].append(float(q['w'])*(1-np.exp(-t)).sum()*POST)
for k,v in cut.items():
    v=np.array(v)
    for i,l in enumerate(('Milky Way (|b|<10) at 0.3','motion below 0.25 deg/day never followed up','both at 0.3'),1): print('reach left,',k,'|',l,dict(zip(HI.tolist(),np.round(v[i]/v[0],2).tolist()))); sh[k+str(i)]=v[i]/v[0]
V={'lane main':MAIN,'lane route 1':np.array(d['main']['E1']),'lane route 2':np.array(d['main']['E2']),'lane without Amendment 4 (Am. 3)':np.array(d['amendment3']['R']),'lane, Amendments 1 and 2 only':np.array(d['amendment2']['R']),'lane, Amendment 1 only (as frozen, repaired)':np.array(d['frozen']['R'])}
c=np.load(B+'/first_and_second_program/check2/data/composite.npz'); V['first referee, no amendment, mistake inside']=np.interp(HI,c['Hs'],c['C'])
V.update({'new: known asteroids, tied to all finds':np.array(rr['reach']['f from all asteroids']),'new: known asteroids, tied to fast finds':np.array(rr['reach']['f from fast asteroids'])}); r3=json.load(open(O+'reach_123.json')); V['new: pointings x0.7 alone, nothing added']=np.array(r3['constants 0.7 only']); V['new: pointings x0.7 + Pan-STARRS by hand']=np.array(r3['constants 0.7 + Pan-STARRS by hand']); V['the same divided by its excess of asteroids']=V['new: pointings x0.7 + Pan-STARRS by hand']/float(sys.argv[2])
V['lane main, Milky Way 0.3']=MAIN*sh['lane_fast1']; V['lane main, Milky Way and slow ones 0.3']=MAIN*sh['lane_fast3']; V['lane main x 2/3 (follow-up, Engelhardt)']=MAIN*2/3; V['new fast, Milky Way and slow ones 0.3']=V['new: known asteroids, tied to fast finds']*sh['known3']
x=HI*0+10**(.2*(22.1-HI)); V['Do et al. 2018, Pan-STARRS alone, printed law']=4*x**4.5*(1+x**1.67)**-1.5*9.18
print('%-48s | expected q 2.5 2.8 3 3.5 4 (H_r to 23) | none | two or fewer of any kind | slope none, two | Rubin limit | q3 to H 25'%'version')
for k,Y in V.items(): x=[L.expect(HI,Y,q,hi=23.25) for q in L.QQ]; print('%-48s |'%k,' '.join('%.1f'%v for v in x),'|',' '.join('%.2g'%L.none(v) for v in x),'|',' '.join('%.2g'%L.none(v,k=2) for v in x),'| %.2f %.2f |'%(L.slope(HI,Y,hi=23.25),L.slope(HI,Y,k=2,hi=23.25)),' '.join('%.1f'%(L.limit(v)*L.DOR[q]) for q,v in zip(L.QQ,x)),'| %.1f'%L.expect(HI,Y,3.))
yf=json.load(open(W+'yearfactors.json')); eng=sum(yf[y] for y in ('2010','2011','2012'))+5*yf['2010']; cn={s['name']:dict(map(tuple,s['data'])) for s in json.load(open(W+'cneos_140.json'))[1]}; al=sum(v.get(y,0) for v in cn.values() for y in range(2005,2013)); t3=sum(cn[s].get(y,0) for s in ('Catalina','Pan-STARRS') for y in range(2005,2013)); print('Engelhardt years: Catalina + Pan-STARRS share of all finds larger than 140 m, 2005 to 2012: %.2f; with a reference year of 2025-26 by large finds instead of small ones: %.2f years, by small ones %.2f'%(t3/al,al/(sum(v.get(y,0) for v in cn.values() for y in (2025,2026))/1.97),eng))
for k in ('lane main','new: known asteroids, tied to all finds','new: known asteroids, tied to fast finds','first referee, no amendment, mistake inside'): e=L.expect(HI,V[k]/POST*eng,3.5,n=1.,lo=5.,hi=19.1,H0=19.1); print('Engelhardt window',k,'all surveys %.0f, their three %.0f, printed 96'%(e,e*t3/al))
print('years 2026/2018-2025 finds larger than 140 m by all:',{y:sum(v.get(y,0) for v in cn.values()) for y in range(2005,2027)}); print('RESULT versions done')
