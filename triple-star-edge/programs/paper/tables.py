"""Makes the tables of the paper from the result files. args: folder of the second program, main folder (with data/), work folder, output folder"""
import sys,json,collections; C2,L1,W,OUT=sys.argv[1:5]; sys.argv=sys.argv[:2]; sys.path.insert(0,C2)
from ck2_lib import *
import os; os.makedirs(OUT,exist_ok=True); F={}
T=sample(); lim=MA01(T['eo'],T['ei'],T['q']); x=np.log10(T['R']/lim); xv=np.log10(T['R']/V22(T['eo'],np.minimum(T['ei'],.8),T['q'])); rng=np.random.default_rng(9)
sx=np.zeros(len(x)); 
for j in range(len(x)):
    n=1500; e=np.clip(T['eo'][j]+min(T['eeo'][j],.3)*rng.normal(size=n),0,.97); r=(T['Po'][j]+min(T['ePo'][j],T['Po'][j]*.3)*rng.normal(size=n))/(T['Pi'][j]+min(T['ePi'][j],T['Pi'][j]*.3)*rng.normal(size=n)); y=np.log10(np.abs(r)/MA01(np.abs(e),0,T['q'][j])); sx[j]=(np.percentile(y,84)-np.percentile(y,16))/2
A1={r['source_id']:r for r in csv.DictReader(open(L1+'data/A.csv'))}; V1={r['source_id']:r for r in csv.DictReader(open(L1+'data/val.csv'))}; first={i for i,r in A1.items() if r['gold']=='1' and V1.get(i,{}).get('strict_sample')=='true'}
s8=pick(T,a_sig=8,strict=1); a8=pick(T,a_sig=8); a5=pick(T); s5=pick(T,strict=1); ed=T['eo']<.9
F.update(n_first=len(first),n_strict8=int((s8&ed).sum()),n_all8=int((a8&ed).sum()),n_strict5=int((s5&ed).sum()),n_two_orbits=int(len(x)),n_strict=int(T['strict'].sum()))
W89=np.log10(.89); below=[j for j in np.argsort(x) if s8[j] and x[j]<W89]; F['seen_below_089_second']=len(below); F['below_ids']=[T['id'][j] for j in below]; F['below_x']=[round(float(x[j]),3) for j in below]
fx=np.array([f(A1[i]['x_MA01']) for i in first]); F['seen_below_089_first']=int((fx<-.05).sum()); F['first_below_ids']=sorted(i for i in first if f(A1[i]['x_MA01'])<-.05)
F['seen_below_all8']=int((a8&(x<W89)).sum())
# random pairs of the second program and the shares found by the injection test
L=[l.split(None,7) for l in open(D+'sim.txt')]; sx_=np.array([float(l[0]) for l in L]); sR=np.array([float(l[4]) for l in L]); se=np.array([float(l[1]) for l in L]); ok=np.array([l[7].startswith('ok') for l in L]); sPo=np.array([float(l[3]) for l in L])
F['sim_n']=len(L); F['sim_found']=int(ok.sum()); B=[(-.6,-.4),(-.4,-.25),(-.25,-.15),(-.15,-.05),(-.05,.05),(.05,.15),(.15,.3),(.3,.45)]; RB=[(1.3,2),(2,3),(3,4),(4,6),(6,9),(9,15),(15,40)]
sh=lambda m:(int(m.sum()),float(ok[m].mean()),float((ok[m].mean()*(1-ok[m].mean())/m.sum())**.5)); F['sim_x']=[(a,b)+sh((sx_>=a)&(sx_<b)) for a,b in B]; F['sim_R']=[(a,b)+sh((sR>=a)&(sR<b)) for a,b in RB]; F['sim_above']=sh(sx_>.05); F['sim_below']=sh(sx_<-.05); F['sim_belowwide']=sh(sx_<-.25); F['sim_near_below']=sh((sx_<-.05)&(sx_>=-.25))
xr=np.array([float(l[7].split()[1]) if l[7].startswith('ok') else np.nan for l in L]); F['sim_moved']=int(((sx_<-.05)&(xr>0)).sum()); F['sim_foundbelow']=int((ok&(sx_<-.05)).sum()); F['sim_spread']=float(1.4826*np.nanmedian(abs(xr[ok]-sx_[ok])))
J=np.where(s8)[0]; rg=np.random.default_rng(3); o=np.repeat(J,200); i=rg.choice(J,len(o)); R=T['Po'][o]/T['Pi'][i]; xx=np.log10(R/MA01(T['eo'][o],T['ei'][i],T['q'][o])); rule=(R>1.25)&(1/T['Pi'][i]-1/T['Po'][o]>.0015); far=sh(sR>=6)[1]
wt=np.ones(len(R)); 
for a,b in RB: m=(R>=a)&(R<b); wt[m]=sh((sR>=a)&(sR<b))[1]/far
wt[R<1.3]=sh((sR>=1.3)&(sR<2))[1]/far; wt=np.minimum(wt,1.2); q=rule&(xx<W89); F['random_below_second']=float(q.sum()/200); F['random_below_weighted']=float(wt[q].sum()/200); F['random_below_allpairs']=float(((R>1.25)&(xx<W89)).sum()/200)
np.savez(W+'/hist.npz',x_seen=x[s8],x_all8=x[a8],x_rand=xx[rule],w_rand=wt[rule],nrep=200)
# random pairs that must be hierarchical in the same way: scaled to the stars seen 0 to 0.35 dex above the edge
up=lambda v,w=None:((v>=0)&(v<.35)).sum() if w is None else w[(v>=0)&(v<.35)].sum()
F['random_below_scaled']=float((wt[q].sum()/200)*up(x[s8])/(up(xx[rule],wt[rule])/200)); F['seen_above_0_035']=int(up(x[s8])); F['random_above_0_035']=float(up(xx[rule],wt[rule])/200)
F['flag_drop_below']=[int((a5&(x<np.log10(.93))&~T['strict']).sum()),int((a5&(x<np.log10(.93))).sum())]; F['flag_drop_above']=[int((a5&(x>.05)&~T['strict']).sum()),int((a5&(x>.05)).sum())]
# survival: first program (precise), second program
surv=collections.defaultdict(dict)
for fn in('ds','d5','d7'):
    for l in open(L1+'data/nb/%s.out'%fn):
        c=l.split(); a=c[0].split(':')
        if len(c)!=11 or a[1] not in 'AB': continue
        z=surv[a[0]].setdefault(a[1],[0,0]); z[1]+=1; z[0]+=int(c[1]=='0' and float(c[10])>=.0055)
s2=collections.defaultdict(dict)
nm={'5631957':'5631957531114701056','1333393':'1333393663859986944','2833475':'2833475171682902528','4549124':'4549124189063300736','1989256':'1989256644804368640'}
for fn in('sN','sA_174','sA_114'):
    for l in open(D+fn+'.out'): c=l.split(); a=c[0].split('_'); g=a[1] if a[0]!='5631957' or a[1]!='gfwd' else 'fwd'; z=s2[nm[a[0]]].setdefault('A' if g=='g1' else 'B',[0,0]); z[1]+=1; z[0]+=int(c[1]=='0')
rv={}
for l in open(W+'/ck2_rvwall.log'):
    c=l.split()
    if 'Ao' in l: a=l.split('Ai ')[1].split()[0].split('+-'); rv[c[0]]=(float(a[0]),float(a[1]),float(l.split('inner seen at')[1].split()[0]),float(l.split('| D ')[1].split()[0]),l.split('tilt ')[1].split()[0],int(l.split(' n ')[1].split()[0]))
false={'6433585551688015360':'inner orbit false (velocities)','3237675505981334272':'inner orbit false (velocities)'}
near=[j for j in np.argsort(x) if a8[j] and ed[j] and x[j]<np.log10(.94*1.2)]; F['n_near_all8']=len(near); F['n_near_strict']=int(sum(bool(T['strict'][j]) for j in near)); rows=[]
for j in near:
    i=T['id'][j]; r=rv.get(i); k=lambda d,n: '%d/%d'%tuple(d[i][n]) if n in d.get(i,{}) else ''
    rows.append(dict(source_id=i,G=round(float(T['G'][j]),2),distance_pc=round(1000/float(T['plx'][j]),1),strict_flag=int(T['strict'][j]),in_first_sample=int(i in first),P_in_d=round(float(T['Pi'][j]),4),P_in_error=round(float(T['ePi'][j]),4),P_out_d=round(float(T['Po'][j]),3),P_out_error=round(float(T['ePo'][j]),3),e_in=round(float(T['ei'][j]),3),e_out=round(float(T['eo'][j]),4),e_out_error=round(float(T['eeo'][j]),4),period_ratio=round(float(T['R'][j]),3),ratio_over_MA01=round(10**float(x[j]),3),ratio_over_MA01_error=round(10**float(x[j])*2.3026*float(sx[j]),3),ratio_over_V22=round(10**float(xv[j]),3),tilt_A_deg=round(float(T['J1'][j]),1),tilt_B_deg=round(float(T['J2'][j]),1),mass_1=round(float(T['M1'][j]),3),mass_2_dark=round(float(T['M2'][j]),3),mass_3_dark=round(float(T['M3'][j]),3),hill_ratio=round(float(T['hill'][j]),3),inner_velocity_factor=r[0] if r else '',inner_velocity_factor_error=r[1] if r else '',velocity_visits=r[5] if r else '',velocity_tilt=('' if not r or r[4]=='open' or r[2]<3 and i!='5631957531114701056' else r[4]),kept_first_tilt_A=k(surv,'A'),kept_first_tilt_B=k(surv,'B'),kept_second_tilt_A=k(s2,'A'),kept_second_tilt_B=k(s2,'B'),note=false.get(i,'')))
w=csv.DictWriter(open(OUT+'/near_edge.csv','w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
S=[]
for j in np.where(a8&ed)[0]: S.append(dict(source_id=T['id'][j],strict_flag=int(T['strict'][j]),in_first_sample=int(T['id'][j] in first),P_in_d=round(float(T['Pi'][j]),5),P_out_d=round(float(T['Po'][j]),4),e_in=round(float(T['ei'][j]),4),e_out=round(float(T['eo'][j]),4),e_out_error=round(float(T['eeo'][j]),4),period_ratio=round(float(T['R'][j]),4),mass_ratio_out=round(float(T['q'][j]),3),log10_ratio_over_MA01=round(float(x[j]),4),log10_error=round(float(sx[j]),4),log10_ratio_over_V22=round(float(xv[j]),4),tilt_A_deg=round(float(T['J1'][j]),1),tilt_B_deg=round(float(T['J2'][j]),1)))
w=csv.DictWriter(open(OUT+'/edge_sample.csv','w'),fieldnames=list(S[0])); w.writeheader(); w.writerows(S)
F['star_x']=float(x[T['id']=='5631957531114701056'][0]); F['star_xv']=float(xv[T['id']=='5631957531114701056'][0]); json.dump(F,open(W+'/facts1.json','w'),indent=1)
print(json.dumps({k:v for k,v in F.items() if k not in('below_ids',)},default=str)[:3300]); print(F['below_ids']); print(len(rows)); 
for r in rows: print(r['source_id'],r['strict_flag'],r['in_first_sample'],r['P_in_d'],r['P_out_d'],r['e_out'],r['ratio_over_MA01'],r['ratio_over_MA01_error'],r['tilt_A_deg'],r['tilt_B_deg'],'|',r['inner_velocity_factor'],r['velocity_tilt'],'|',r['kept_first_tilt_A'],r['kept_first_tilt_B'],r['kept_second_tilt_A'],r['kept_second_tilt_B'],r['note'][:12])
