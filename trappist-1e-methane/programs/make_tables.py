"""Tables of the paper from the output files of the three light-curve fits (results/). Needs numpy, scipy.   python programs/make_tables.py"""
import os,csv,json,numpy as np
from scipy import stats
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); T=json.load(open('results/third.json')); C=json.load(open('results/compare.json')); M=json.load(open('results/map.json'))
VIS=['01331001','01331002','01331003','01331104','06456001','06456003','06456015','06456004','06456005','06456002','09256006','09256008','09256009','09256007','09256010','09256011','12492001','09256012','09256013']
VIS=['01331003','01331001','01331104','01331002']+VIS[4:]
DAY=dict(zip(['01331003','01331001','01331104','01331002','06456001','06456003','06456015','06456004','06456005','06456002','09256006','09256008','09256009','09256007','09256010','09256011','09256012','12492001','09256013'],
 '2023-06-22 2023-06-28 2023-07-23 2023-10-28 2024-07-05 2024-07-11 2024-12-10 2025-06-05 2025-06-11 2025-06-17 2025-06-29 2025-07-11 2025-07-18 2025-10-29 2025-11-05 2025-11-17 2025-11-23 2025-12-11 2026-06-06'.split())); VIS=sorted(VIS,key=DAY.get)
name=lambda v:v[:5].lstrip('0')+'-'+v[5:]; old=lambda v:v[:5]=='01331'
def w(f,h,rows):
    with open('tables/'+f,'w',newline='') as o: q=csv.writer(o,lineterminator='\n'); q.writerow(h); q.writerows(rows)
    print(f,len(rows))
g=lambda x,n=5:'' if x is None or not np.isfinite(x) else f'{x:.{n}f}'
sig=lambda t,n:stats.norm.isf(stats.t.sf(t,n-1)) if t>0 else -stats.norm.isf(stats.t.sf(-t,n-1))   # one-sided chance of Student's t written as Gaussian sigma
RAT=(.07079/.08590)**2   # depth of e over depth of b
AIR={'CH4|0.06|1.5':'6% CH4, clear, 1.5 bar','CO2|0.01|1':'1% CO2, clear, 1 bar'}; rows=[]
for k,a in AIR.items():
    j=T[k+'|main']; er={tuple(l):j['C'][i][i]**.5 for i,l in enumerate(j['lab'])}; x={tuple(l):j['x'][i] for i,l in enumerate(j['lab'])}
    for p,pl in ((4,'e'),(1,'b')):
        for v in VIS:
            if (v,p) in x:
                q=lambda t:(C['A'][k][t].get(f'{v}|{p}',np.nan)); se=lambda t:float(np.sqrt((np.array(j['w'])**2)@(np.array(C['err'][t][f'{v}|{p}'])**2))) if f'{v}|{p}' in C['err'][t] else np.nan; rows.append([a,pl,name(v),DAY[v],g(x[v,p]),g(er[v,p]),g(q('P1')),g(se('P1')),g(q('P2')),g(se('P2')),g(q('DEP')) if p==4 else '','flare during the transit' if v=='06456001' and p==4 else ''])
w('strength_per_visit.csv','air planet visit date fit3 fit3_error fit1 fit1_own_error fit2 fit2_own_error deposit_25069868 note'.split(),rows)
w('strength_per_visit_all_versions.csv','air version planet visit strength error'.split(),[[f'{"%g"%(100*float(k.split("|")[1]))}% {k.split("|")[0]}, {k.split("|")[2]} bar',k.split('|')[3],'e' if l[1]==4 else 'b',name(l[0]),g(j['x'][i],4),g(j['C'][i][i]**.5,4)] for k,j in T.items() for i,l in enumerate(j['lab'])])
R=[]
def plain(k,t,sel,p=4):
    y=np.array([C['A'][k][t].get(f'{v}|{p}',np.nan) for v in VIS if sel(v)]); y=y[np.isfinite(y)]; n=len(y); m,s=y.mean(),y.std(ddof=1)/n**.5; return [n,g(m),g(s),g(sig((1-m)/s,n),2),g(sig(m/s,n),2)]
G=[('4 visits of 2023',old),('15 visits since',lambda v:not old(v)),('15 since, without 6456-001',lambda v:not old(v) and v!='06456001'),('all 19',lambda v:True),('all, without 6456-001',lambda v:v!='06456001')]
for k,a in AIR.items():
    r=T[k+'|main']['res']
    for lab,q in (('4 visits of 2023','e old'),('15 visits since','e new'),('all 19','e all'),('all 19 minus mean of b','e all - mean b'),('15 pairs e minus b','pairs'),('b alone','b in e units')): u=r[q]; n={'e old':4,'e new':15,'e all':19,'e all - mean b':19,'pairs':15,'b in e units':15}[q]; R.append([a,'fit 3 (main)',lab,n,g(u[0]),g(u[1]),g(u[4],2),g(sig(u[3],n),2)])
    for t,nm in (('P3L','fit 3, plain mean'),('P1','fit 1, plain mean'),('P2','fit 2, plain mean'),('DEP','table of deposit 25069868, plain mean')):
        for lab,s in G: R.append([a,nm,lab]+plain(k,t,s))
        if t!='DEP':
            y=np.array([C['A'][k][t][f'{v}|4']-RAT*C['A'][k][t][f'{v}|1'] for v in VIS if f'{v}|4' in C['A'][k][t] and f'{v}|1' in C['A'][k][t]]); n=len(y); m,s=y.mean(),y.std(ddof=1)/n**.5; R.append([a,nm,'pairs e minus b',n,g(m),g(s),g(sig((1-m)/s,n),2),g(sig(m/s,n),2)])
            y=RAT*np.array([C['A'][k][t][f'{v}|1'] for v in VIS if f'{v}|1' in C['A'][k][t]]); n=len(y); m,s=y.mean(),y.std(ddof=1)/n**.5; R.append([a,nm,'b alone',n,g(m),g(s),g(sig((1-m)/s,n),2),g(sig(m/s,n),2)])
w('means.csv','air fit group visits strength error excluded_sigma seen_sigma'.split(),R)
w('versions.csv','air group main v1 v2 v3 v4 v5 v6 v7 weakest'.split(),[[f'{"%g"%(100*float(f))}% {gg}, {pp} bar',q]+[g(T[f'{gg}|{f}|{pp}|{v}']['res'][q][4],2) for v in ('main','v1','v2','v3','v4','v5','v6','v7')]+[g(min(T[f'{gg}|{f}|{pp}|{v}']['res'][q][4] for v in ('main','v1','v2','v3','v4','v5','v6','v7')),2)] for gg,f,pp in (('CH4','0.06','1.5'),('CH4','0.06','0.01'),('CH4','0.001','1'),('CO2','0.01','1'),('CO2','0.0004','1')) for q in ('e old','e new','e all','e all - mean b','pairs')])
PS=['0.001','0.003','0.01','0.03','0.1','0.3','1']; FR=['1e-05','0.0001','0.001','0.01','0.06','0.3']; mm=[]
for f in FR:
    for p in PS: q=M[f'map|CH4|{f}|{p}'] if f'map|CH4|{f}|{p}' in M else M[f'map|CH4|{f}|{float(p)}']; al=[q[o][c][4] for o in q for c in ('e all','e all - mean b','pairs')]; assert len(al)==18; mm.append([f,p,g(q['main']['e all'][4],2),g(min(al),2)])
w('map_methane.csv','share_of_CH4 pressure_bar excluded_sigma_main excluded_sigma_weakest_of_18'.split(),mm)
nm=[k for k in M if not k.startswith('map')]; w('named_airs.csv','air strength_all_19 error excluded_all_main excluded_all_weakest strength_new error_new excluded_new_main excluded_new_weakest'.split(),[[n.replace('lane','template of fits 1 and 2').replace('own ','').replace('printed ','Glidden et al. 2025: '),g(M[n]['main']['e all'][0]),g(M[n]['main']['e all'][1]),g(M[n]['main']['e all'][4],2),g(min(M[n][o]['e all'][4] for o in M[n]),2),g(M[n]['main']['e new'][0]),g(M[n]['main']['e new'][1]),g(M[n]['main']['e new'][4],2),g(min(M[n][o]['e new'][4] for o in M[n]),2)] for n in nm])
WL=1.7+.1*np.arange(35); S=[]
for t,n in (('P1','fit 1'),('P2','fit 2'),('P3','fit 3')):
    for key,d in C['spec'][t].items():
        v,p=key.split('|')
        for i in range(35): S.append([n,'e' if p=='4' else 'b',name(v),g(WL[i],2),g(d[i],1),g(C['err'][t][key][i],1)])
w('spectra_per_visit.csv','fit planet visit wavelength_um light_lost_ppm error_ppm'.split(),S)
mean=[]
for i in range(35):
    r=[g(WL[i],2)]
    for p in ('4','1'):
        Y=np.array([C['spec']['P3'][k] for k in C['spec']['P3'] if k.endswith('|'+p)]); E=np.array([C['err']['P3'][k] for k in C['err']['P3'] if k.endswith('|'+p)]); Y=Y-(Y/E**2).sum(1,keepdims=True)/(1/E**2).sum(1,keepdims=True); W=1/E[:,i]**2; m=(Y[:,i]*W).sum()/W.sum(); sc=max(1,((Y[:,i]-m)**2*W).sum()/(len(W)-1)); r+=[g(m,1),g((sc/W.sum())**.5,1)]
    mean.append(r)
w('mean_spectrum.csv','wavelength_um e_ppm e_error b_ppm b_error'.split(),mean)
Z=np.load('results/templates.npz'); w('templates.csv',['wavelength_um']+list(Z['names']),[[g(WL[i],2)]+[g(x,2) for x in Z['t'][:,i]] for i in range(35)])
# ---------- the two tables of the paper
D={(r[0],r[1],r[2]):r for r in R}; a='6% CH4, clear, 1.5 bar'; sg=lambda x:('$-$' if float(x)<0 else '+')+'%.2f'%abs(float(x))
def cell(k): r=D[k]; return f'{sg(r[4])} $\\pm$ {float(r[5]):.2f} ({float(r[6]):.1f})'
L=[]
for lab,m,p in (('4 visits of 2023','4 visits of 2023','4 visits of 2023'),('\\textbf{15 visits since}','15 visits since','15 visits since'),('the same without the flare visit',None,'15 since, without 6456-001'),('all 19','all 19','all 19'),('15 pairs, e minus b','15 pairs e minus b','pairs e minus b'),('planet b alone','b alone','b alone')):
    L.append(' & '.join([lab,cell((a,'fit 3 (main)',m)) if m else cell((a,'fit 3, plain mean',p))+'$^*$',cell((a,'fit 1, plain mean',p)),cell((a,'fit 2, plain mean',p))])+'\\\\')
open('tex/tab_main.tex','w').write('\n'.join(L)+'\n')
N={r['air']:r for r in csv.DictReader(open('tables/named_airs.csv'))}; Q={(r['air'],r['group']):r for r in csv.DictReader(open('tables/versions.csv'))}; f1=lambda x:('$-$' if float(x)<0 else '')+'%.1f'%abs(float(x)); L=[]
def row(lab,k): r=N[k]; L.append(f"{lab} & {sg(r['strength_all_19'])} $\\pm$ {float(r['error']):.2f} & {f1(r['excluded_all_main'])} & {f1(r['excluded_all_weakest'])} & {f1(r['excluded_new_main'])} & {f1(r['excluded_new_weakest'])}\\\\")
L.append('\\multicolumn{6}{l}{\\emph{the air tested by the rule, and changes to it}}\\\\'); row('6\\% methane, clear, 1.5 bar, 250 K','6% CH4 1.5 bar, plain'); row('\\quad with absorption by N$_2$ and bending of light','6% CH4 1.5 bar, N2 and refraction'); row('\\quad 300 K','6% CH4 1.5 bar at 300 K'); row('\\quad 200 K','6% CH4 1.5 bar at 200 K'); row('\\quad cooler with height, 280 to 200 K','6% CH4 1.5 bar, adiabat 280-200 K')
u=T['CH4|0.06|0.01|main']['res']['e all']; A1,A2=Q[('6% CH4, 0.01 bar','e all')],Q[('6% CH4, 0.01 bar','e new')]; L.append(f"6\\% methane above clouds at 10 mbar & {sg(u[0])} $\\pm$ {u[1]:.2f} & {f1(A1['main'])} & {f1(A1['weakest'])} & {f1(A2['main'])} & {float(A2['weakest']):.2f}\\\\")
row('0.1\\% methane, clear, 1 bar','CH4 0.1% 1 bar, N2 and refraction'); L.append('\\addlinespace[3pt]\\multicolumn{6}{l}{\\emph{best models of \\citet{Glidden2025}, clear, bending of light counted}}\\\\')
row('0.01 bar of methane in 100 bar of N$_2$','Glidden et al. 2025: CH4 0.0001 in 100 bar N2, refraction'); row('0.001 bar of methane in 100 bar of N$_2$','Glidden et al. 2025: CH4 1e-05 in 100 bar N2, refraction'); row('0.001 bar of methane in 10 bar of N$_2$','Glidden et al. 2025: CH4 0.0001 in 10 bar N2, refraction')
open('tex/tab_air.tex','w').write('\n'.join(L)+'\n'); print('RESULT tables')
