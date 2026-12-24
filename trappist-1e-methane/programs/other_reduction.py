"""Our methane pattern fitted to the combined spectra that Waqas and Hidayat published with their code (doi:10.5281/zenodo.24491465, folder results/): an extraction from the raw files with another pipeline.
Needs their four csv files in the folder given as first argument. Written after all our own results."""
import sys,os,csv; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'fit1')); import numpy as np, rocky_tmpl as TT, rocky_model as M
X=TT.tables(250); out=[]
for f in ('e_uncorrected','e_bcorr_diff','e_bcorr_ratio','b_combined'):
    q=np.array([[float(r[k]) for k in ('wave_low_um','wave_high_um','wave_mid_um','depth_ppm','err_ppm')] for r in csv.DictReader(open(f'{sys.argv[1]}/trappist1_{f}.csv'))]); q=q[np.isfinite(q[:,3])&(q[:,0]>1.65)&(q[:,1]<5.15)]; sc=.6792 if f[0]=='b' else 1.
    for nm,mix,p in (('6% CH4, clear, 1.5 bar',{'CH4':.06},1.5),('1% CO2, clear, 1 bar',{'CO2':.01},1.)):
        nu,d=M.depth(X,mix,p); t=np.array([d[(1e4/nu>=a)&(1e4/nu<b)].mean() for a,b in q[:,:2]]); l=np.log(q[:,2]); A=np.c_[t,np.ones(len(t)),l,l*l]; W=1/(q[:,4]*sc)**2; C=np.linalg.inv((A*W[:,None]).T@A); b=C@((A*W[:,None]).T@(q[:,3]*sc)); r=q[:,3]*sc-A@b; c2=(r*r*W).sum()/(len(t)-4); s=C[0,0]**.5*max(1,c2)**.5
        out.append([f,nm,len(t),'%.3f'%b[0],'%.3f'%s,'%.2f'%c2]); print(*out[-1],'excluded at %.1f'%((1-b[0])/s))
w=csv.writer(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../tables/other_reduction.csv'),'w'),lineterminator='\n'); w.writerow(['spectrum','air','channels','strength','error','chi2_per_dof']); w.writerows(out); print('RESULT other reduction',len(out))
