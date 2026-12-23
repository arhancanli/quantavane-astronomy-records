"""Third program, last part: free relation against relation with control planets, planets where a ring as large as Saturn's can exist in rock and where a tilt can last, limits with the values of the discovery papers, weight of single planets."""
import os,sys,math,json,csv; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); 
from third_size import *; import third_influence as I; H=os.path.dirname(os.path.abspath(__file__))
S=A.S; C=A.C; q=dirs(); D=gain(q,SAT); print('mean ln gain of the ring model %.3f, 16-84 percent %.3f to %.3f'%(D.mean(),*np.quantile(D,[.16,.84])))
def wc(S,C,D=D,elig=None):
    y,se=yz(S); X=dm(S); yc,sc=yz(C); Xc=dm(C); n=len(S); return post(np.r_[y,yc],np.r_[X,Xc],np.r_[se,sc],np.r_[np.broadcast_to(np.atleast_2d(D),(n,len(D))),np.zeros((len(C),len(D)))],elig=np.r_[np.ones(n,bool) if elig is None else elig,np.zeros(len(C),bool)],n=3000)
y,se=yz(S); a=post(y,dm(S),se,D); out('free relation, 60 cool planets alone',a); b=wc(S,C); out('with 52 control planets',b)
np.savetxt(H+'/../data/posterior.csv',np.c_[ff,a['p']/a['p'].sum(),b['p']/b['p'].sum()],delimiter=',',header='share,p_60_alone,p_with_control',comments='',fmt='%.6g')
# physics as in third_run2
YY=np.r_[y,yz(C)[0]]; XX=np.r_[dm(S),dm(C)]; cf=np.linalg.lstsq(XX,YY,rcond=None)[0]; Rm=np.exp(dm(S)@cf); g=lambda k:np.array([p[k] for p in S]); M,ax,Ms,F,P=map(g,('M','a','Ms','F','P')); e=np.nan_to_num(g('e')); age=np.where(np.isnan(g('age')),3.,g('age')); rho=1.326*.9354*M/Rm**3; T=278.*F**.25
G=6.674e-11; MJ=1.898e27; RJ=7.1492e7; Mo=1.989e30; au=1.496e11; yr=3.156e7; mp,rp,ms,aa=M*MJ,Rm*RJ,Ms*Mo,ax*au*np.sqrt(1-e**2); tau=.26*mp*rp**2*1.76e-4/(1.5*G*ms**2*rp**5/aa**6)/yr/1e9*1e5; ro=2.456*(rho/2.5)**(1/3)
mag={r['name']:r['mag_v'] for r in csv.DictReader(open(H+'/../data/catalogue_rows.csv'))}; w=[]
for i,p in enumerate(S): w.append(dict(name=p['name'],black_ring_K=round(float(T[i])),planet_density=round(float(rho[i]),2),rock_ring_edge=round(float(ro[i]),2),tilt_time_Gyr=float('%.3g'%tau[i]),tilt_lasts=bool(tau[i]>age[i]),full_ring=bool(ro[i]>=2.27),V=mag.get(p['name'],'')))
json.dump(w,open(H+'/../data/where.json','w'),indent=0); k=[x for x in w if x['tilt_lasts'] and x['full_ring']]; print('tilt lasts',sum(x['tilt_lasts'] for x in w),'full ring in rock',sum(x['full_ring'] for x in w),'both',len(k),[(x['name'],x['V'],x['black_ring_K']) for x in k])
print('ages missing',int(np.isnan(g('age')).sum()))
f=H+'/../data/checked_values.csv'
if os.path.exists(f):
    V={r['name']:r for r in csv.DictReader(open(f))}; S2=[]
    for p in S:
        p=dict(p); v=V.get(p['name'])
        if v: p['R']=float(v['radius_paper']); p['er']=float(v['radius_err_paper'])/p['R']; p['M']=float(v['mass_paper'])
        if p['M']>=.3: S2.append(p)
    o,w1=None,None; r=wc(S2,C); out('values of the papers for %d planets, %d planets left'%(len(V),len(S2)),r)
a_,o_,db,z,c,_=I.run(S,C); print('one planet left out: limit between %.4f (without %s) and %.4f (without %s); all %.4f; largest offset %.2f sigma (%s), Bayes number %.2f'%(min(o_),S[int(np.argmin(o_))]['name'],max(o_),S[int(np.argmax(o_))]['name'],a_,z.max(),S[int(np.argmax(z))]['name'],db[int(np.argmax(z))]))
json.dump([dict(name=S[k]['name'],limit_without=round(o_[k],4),ring_odds=round(float(db[k]),3),offset_sigma=round(float(z[k]),2)) for k in range(60)],open(H+'/../data/influence.json','w'),indent=0)
# two solutions: how much worse the best fit with all planets ringed is
print('RESULT third_where done')
