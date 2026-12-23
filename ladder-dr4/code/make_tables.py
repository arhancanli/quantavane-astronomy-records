"""Writes the tables of the release from the second program (star lists, parallaxes, corrections, cluster values) and from the first one (its 16 cluster Cepheids and its giants). usage: WORK=... python make_tables.py"""
import os,sys,csv,io,contextlib,math,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); O=os.path.join(HERE,'..','data'); os.makedirs(O,exist_ok=True); sys.path.insert(0,HERE+'/program2')
import a2,b2
from c2 import *
B,ZW=-3.299,-.217
def out(f,h,L):
    with open(os.path.join(O,f),'w',newline='') as fo: w=csv.writer(fo,lineterminator='\n'); w.writerow(h); w.writerows(L)
    print(f,len(L))
r=lambda x,n=1:'' if x is None or not np.isfinite(x) else f'{x:.{n}f}'
N=[t['name'] for t in T21 if not t['bad'] and np.isfinite(t['pi']) and S3.get(t['name']) and S4.get(t['name'])]
q=contextlib.redirect_stdout(io.StringIO())
with q: G4=b2.run(4); G3=b2.run(3)
gi=G4[0]; f=fit(N,4,B,ZW,gi[0]/1000,math.hypot(gi[1],5)/1000)
S=f['S']; T=[next(t for t in T21 if t['name']==n) for n in f['names']]; s3=[S3[n] for n in f['names']]; p4,p3=1000*corr4(S),1000*corr3(s3)
L=[]
for i,(n,t,s,u) in enumerate(zip(f['names'],T,S,s3)):
    mu=t['mW']-f['M']-B*(t['logP']-1)-ZW*t['fe']; ph=1e6*10**(-.2*(mu+5)); gp=1000*F(s['gparallax'])
    L.append([n,u['source_id'],s['source_id'],s['ra'],s['dec'],r(F(s['gmag']),3),r(F(s['bp_rp']),3),t['logP'],t['mW'],t['s'],t['fe'],r(1000*F(u['parallax']),2),r(1000*F(u['parallax_error']),2),r(1000*F(u['parallax'])-p3[i],2),r(p3[i],2),r(1000*F(s['parallax']),2),r(1000*F(s['parallax_error']),2),r(1000*F(s['z']),2),r(p4[i],2),r(F(s['gof']),2),s['unrel'],s['astrometry_origin'],r(gp,2),r(ph,1),r(p4[i]-f['d']-ph,1),r(f['z'][i],2)])
out('cepheids_hst.csv','name,gaia_dr3_id,gaia_dr4_id,ra_deg,dec_deg,G,BP_RP,logP,mW_H,e_mW_H,Fe_H,plx_dr3_uas,e_plx_dr3_uas,bias_dr3_uas,plx_dr3_corr_uas,plx_dr4_uas,e_plx_dr4_uas,bias_dr4_uas,plx_dr4_corr_uas,gof_dr4,unreliable_dr4,gaia_source_origin,gaia_source_plx_uas,plx_photometric_uas,residual_uas,residual_in_errors'.split(','),L)
a,d=col(S,'ra'),col(S,'dec'); C=pairV(a,d,a,d,4)+calcZ(col(S,'gmag'),cc4(S),a,d,nargout=3)[2]; C3=pairV(a,d,a,d,3)
out('cepheids_hst_cov_dr4.csv',f['names'],[[f'{1e6*x:.3f}' for x in v] for v in C]); out('cepheids_hst_cov_dr3.csv',f['names'],[[f'{1e6*x:.3f}' for x in v] for v in C3])
tr=[[n,s['source_id'],r(F(s['gmag']),2),r(1000*F(s['parallax']),1),r(1000*F(s['parallax_error']),1),r(1000*F(s['gparallax']),1),s['astrometry_origin'],'yes' if n in N else 'no'] for n,s in S4.items() if s and s['astrometry_origin']!='all_source_astrometry']
out('gaia_source_differs.csv','name,gaia_dr4_id,G,plx_ordinary_uas,e_plx_ordinary_uas,plx_gaia_source_uas,gaia_source_origin,used_in_fit'.split(','),tr); print('HST Cepheids with a DR4 row',sum(1 for s in S4.values() if s))
# cluster Cepheids of the published gold list
with q: K4={x[0]['Cepheid']:x for x in a2.build(4,full=True)}; K4p={x[0]['Cepheid'] for x in a2.build(4)}; K3={x[0]['Cepheid']:x for x in a2.build(3,full=True)}
import pickle; c4,c3=(pickle.load(open(D+f'cl_fit{k}.pkl','rb')) for k in (4,3)); full=list(K4.values()); dd,CC,zc,_=a2.vec(full,4); CC=CC+zc; ie={x[0]['Cepheid']:(1000*dd[i],1000*CC[i,i]**.5) for i,x in enumerate(full)}
sys.path.insert(1,HERE+'/program1'); sys.argv=['h0.py','unblind']; import ceph_vs_cluster as cc,h0,cluster_zp as cz
p1={}
b=io.StringIO()
with contextlib.redirect_stdout(b): cc.run('dr4')
for m in re.finditer(r'^  (\S+) +G +[\d.]+ diff +([+-][\d.]+) \+- +([\d.]+) good (\d)  cluster (\d+) \+- ([\d.]+) \((\d+)',b.getvalue(),re.M): p1[nm(m[1])]=m.groups()[1:]
L=[]
for t in a2.T:
    if int(t['recno'])>34: continue
    k=t['Cepheid']; x=K4.get(k); s=x[1] if x else (None if k.startswith('ATO') else a2.star(t,4)); y=K3.get(k); u=y[1] if y else None; A,Bc=c4.get(t['Cluster']),c3.get(t['Cluster']); w=p1.get(nm(k))
    use='primary' if k in K4p else 'full only' if k in K4 else 'no'; why='' if use=='primary' else 'published membership probability below 0.10' if use=='full only' else 'did not receive the hidden offset (G > 11.5)' if k.startswith('ATO') else 'cluster not accepted by the common rule'
    e=ie.get(k,(None,None)); cp=(lambda c:[r(1000*c['m']),r(1000*c['e']),r(c['n'],0)] if c else ['','',''])
    L.append([k,t['Cluster'],t['Pmemb'],t['Sep'],r(F(s['gmag']),2) if s else '',r(F(s['gof']),1) if s else '',s['source_id'] if s else '',t['plxCl'],t['e_plxCl']]+cp(Bc)+cp(A)+[r(1000*F(u['parallax'])) if u else '',r(1000*F(u['parallax_error'])) if u else '',r(1000*(F(u['parallax'])-corr3([u])[0])) if u else '',r(1000*F(s['parallax'])) if s else '',r(1000*F(s['parallax_error'])) if s else '',r(1000*F(s['z'])) if s else '',r(e[0]),r(e[1]),'yes' if nm(k) in a2.HST else 'no',use,why]+(list(w) if w else ['']*6))
out('cepheids_in_clusters.csv','cepheid,cluster,membership_prob_pub,separation_pc_pub,G,gof_dr4,gaia_dr4_id,cluster_plx_dr3_pub_uas,e_cluster_plx_dr3_pub_uas,cluster_plx_dr3_uas,e_cluster_plx_dr3_uas,members_dr3,cluster_plx_dr4_uas,e_cluster_plx_dr4_uas,members_dr4,cepheid_plx_dr3_uas,e_cepheid_plx_dr3_uas,bias_dr3_uas,cepheid_plx_dr4_uas,e_cepheid_plx_dr4_uas,bias_dr4_uas,cepheid_minus_cluster_dr4_uas,e_difference_uas,hst_photometry,sample,reason,prog1_difference_uas,prog1_e_difference_uas,prog1_good_astrometry,prog1_cluster_plx_uas,prog1_e_cluster_plx_uas,prog1_members'.split(','),L)
for g,dr in ((G4,4),(G3,3)):
    X,by=g[1],g[2]; cn=lambda c:(1000*float(by[c][1]@np.array([z['p'] for z in by[c][0]])),int((by[c][1]>0).sum()))
    out(f'giants_dr{dr}.csv','cluster,gaia_id,G,BP_RP,plx_uas,e_plx_uas,plx_corr_uas,minus_cluster_uas,e_difference_uas,cluster_faint_mean_uas,cluster_faint_stars'.split(','),[[o[0],o[5]['source_id'],r(o[1],3),r(o[2],3),r(1000*F(o[5]['parallax']),2),r(1000*F(o[5]['parallax_error']),2),r(1000*o[5]['p'],2),r(1000*o[3],2),r(1000*o[4],2),r(cn(o[0])[0],2),cn(o[0])[1]] for o in X])
P=cz.cluster_means(cz.sample(),cz.load('dr4')); BB=[x for x in cz.bright(cz.sample(),cz.load('dr4'),P) if 6<=x[3]<10.8 and 1<=x[4]<2.2]
nam={}
for l in open(W+'/program1/hr_clusters.tsv'):
    v=l.split('\t')
    if len(v)>5: nam[v[1].strip()]=v[0].strip()
out('giants_dr4_program1.csv','cluster,gaia_dr3_id,G,BP_RP,minus_cluster_uas,e_difference_uas,cluster_faint_mean_uas'.split(','),[[nam.get(str(x[0]),x[0]),x[7],r(x[3],3),r(x[4],3),r(x[1],2),r(x[2],2),r(x[5],2)] for x in BB])
