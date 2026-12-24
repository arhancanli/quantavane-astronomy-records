"""RULE2 parts 2 and 3, read-out: share of the flyby family that agrees with the measured motion, distance reading, geometry."""
import sys,os,glob,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from scipy.stats import chi2; from gal2 import *; import warnings; warnings.filterwarnings('ignore')
Z=np.load(H+'/data/m2_result.npz'); PC=Z['pieces']; SYS=.015
def wq(x,w,q): k=np.isfinite(x); i=np.argsort(x[k]); c=np.cumsum(w[k][i]); return np.interp(np.array(q)*c[-1],c,x[k][i])
def chance(O):   # O columns: 0 hole 1 start 2 end 3 n | 4-8 along at -34.5,-31.5,-28.5,-33.7,-30 | 9-13 distance kpc | 14-18 across | 19 dVr | 20 height
    c=np.zeros(len(O)); n=np.zeros(len(O)); 
    for j,a in enumerate((-34.5,-31.5,-28.5)): k=O[:,2]>a-1; c+=np.where(k,(O[:,4+j]-PC[j,0])**2/(PC[j,1]**2+SYS**2),0); n+=k
    ac=np.nanmean(np.where(O[:,2:3]>np.array([[-35.5,-32.5,-29.5]]),O[:,14:17],np.nan),1); c+=(ac-Z['across'])**2/(Z['across_e']**2+SYS**2); return chi2.sf(c,n+1)
def main():
 R={}
 for g in('log19','modern'):
     S=[]; A=[]
     for f in sorted(glob.glob(H+f'/data/fam2_{g}_[1-4].npz')):
         q=np.load(f); O,W,L=q['O'].astype(float),q['W']/q['W'].sum(),q['L']; p=chance(O); ok=p>.0027; v=np.abs(O[:,19])<1; ess=lambda w: w.sum()**2/(w**2).sum() if w.sum()>0 else 0
         s1=W[ok].sum(); s2=W[ok&v].sum()/W[v].sum(); S.append((s1,s2)); print(g,f[-5],'draws',int(q['n']),'effective %.0f'%ess(W),'share that agrees %.4f'%s1,'(effective %.0f, best picture among them %.1f, best of all %.1f)'%(ess(W[ok]),L[ok].max() if ok.any() else np.nan,L.max()),'| with |dVr|<1: effective %.0f share %.4f'%(ess(W[v]),s2),'| along at -31.5 16/50/84 %%: %.2f %.2f %.2f'%tuple(wq(O[:,5],W,[.16,.5,.84]))); A.append((O,W*ess(W)))
     if not A: continue
     O=np.concatenate([a[0] for a in A]); W=np.concatenate([a[1] for a in A]); W/=W.sum(); v=np.abs(O[:,19])<1; p=chance(O)>.0027; S=np.array(S)
     print('==',g,'all seeds: share %.4f (runs %.4f to %.4f); with |dVr|<1 %.4f (runs %.4f to %.4f)'%(W[p].sum(),S[:,0].min(),S[:,0].max(),W[p&v].sum()/W[v].sum(),S[:,1].min(),S[:,1].max()))
     for t,k in(('all',np.ones(len(O),bool)),('|dVr|<1',v)):
         q=[.025,.16,.5,.84,.975]; print('  ',t,'along at -34.5',wq(O[k,4],W[k],q).round(2),' -31.5',wq(O[k,5],W[k],q).round(2),' across at -31.5',wq(O[k,15],W[k],q).round(2),'at -30',wq(O[k,18],W[k],q).round(2),' along<0.05: %.3f'%(W[k&(O[:,5]<.05)].sum()/W[k].sum())); print('      distance behind the stream at -31.5, pc',(wq(O[k,10],W[k],q)*1e3).round(0),' at -33.7',(wq(O[k,12],W[k],q)*1e3).round(0)); R[g+('' if t=='all' else '_v')]=dict(share=float(W[p&k].sum()/W[k].sum()),lo=float(S[:,0 if t=='all' else 1].min()),hi=float(S[:,0 if t=='all' else 1].max()),along=wq(O[k,5],W[k],q).tolist(),dist=(wq(O[k,10],W[k],q)*1e3).tolist(),across30=wq(O[k,18],W[k],q).tolist())
     x=np.concatenate([O[:,9+j] for j in range(3)])*1e3; y=np.concatenate([O[:,4+j] for j in range(3)]); w=np.concatenate([W*(O[:,2]>a-1) for a in(-34.5,-31.5,-28.5)]); k=np.isfinite(x)&(np.abs(x)<700)&(w>0); x,y,w=x[k],y[k],w[k]; mx,my=(w*x).sum()/w.sum(),(w*y).sum()/w.sum(); b=(w*(x-mx)*(y-my)).sum()/(w*(x-mx)**2).sum(); a=my-b*mx; sc=np.sqrt((w*(y-a-b*x)**2).sum()/w.sum()); r=(w*(x-mx)*(y-my)).sum()/np.sqrt((w*(x-mx)**2).sum()*(w*(y-my)**2).sum())
     d=(Z['along']-a)/b; e=np.sqrt(Z['along_e']**2+SYS**2+sc**2/3)/b; print('   line: along = %+.4f %+.4f mas/yr per 100 pc, scatter %.3f, correlation %.3f -> spur %+.0f +- %.0f pc behind the stream (motion alone +- %.0f)'%(a,b*100,sc,r,d,e,np.hypot(Z['along_e'],SYS)/b)); R[g].update(slope=float(b*100),zero=float(a),scatter=float(sc),d=float(d),e=float(e))
     F,w0,pot=galaxy(g); tr=track(F,w0,pot,45,55,.1); n=len(tr[0]); q=np.array([F.to_gal(*tr[:,i]) for i in range(n)]); i=np.argmin(np.abs(tr[0]+31.5)); print('   stream at -31.5: distance %.2f kpc, mu1 %.2f, plain geometry mu/d = %.3f per 100 pc'%(tr[2,i],tr[3,i],-tr[3,i]/tr[2,i]/10))
     for dd in(d,250.):
         s=F.to_gal(-31.5,tr[1,i]+1.15,tr[2,i]+dd/1e3,0,0,0)[:3]; j=np.argmin(((q[:,:3]-s)**2).sum(1)); L=np.cross(q[j,:3],q[j,3:]); L/=np.linalg.norm(L); rh=q[j,:3]/np.linalg.norm(q[j,:3]); u=s-q[j,:3]; print('   spur 1.15 deg beside, %.0f pc behind: out of the orbital plane %.0f pc, outside in the plane %.0f pc, total %.0f; r = %.1f kpc'%(dd,abs(u@L)*1e3,u@rh*1e3,np.linalg.norm(u)*1e3,np.linalg.norm(q[j,:3])))
         R[g]['geo%d'%(1 if dd==250. else 0)]=[float(abs(u@L)*1e3),float(u@rh*1e3)]
 json.dump(R,open(H+'/data/fam2_result.json','w'),indent=1); print('RESULT fam2 read')
if __name__=='__main__': main()
