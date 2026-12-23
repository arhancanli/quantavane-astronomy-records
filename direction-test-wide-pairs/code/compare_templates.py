"""Template functions d(u) (speed) and e(u) (velocity direction): first version, repaired version, second program."""
import sys
from direction import *
out=open(os.path.join(O,'templates.txt'),'w')
def say(*a): print(*a);print(*a,file=out)
def runs(nm): return np.array(tables(nm,'r'))
E8=np.array([.12,.3,.5,.8,1.3,2.,3.2,6.,14.]);UU=np.sqrt(E8[1:]*E8[:-1]);n0=runs('newton').mean(0);R={}
say('normal-score definition, eight bins of u, centres',UU.round(2))
for nm in ('main','step120','su','qu','turn','fl','simple','odd','wide60','two_q1','two_q05','mix'):
    r=runs(nm)
    if not len(r): continue
    m=r.mean(0);e=r.std(0,ddof=1)/len(r)**.5 if len(r)>1 else 0*m;R[nm]=(m,e);say(f'{nm:8s} runs {len(r):2d} d',' '.join(f'{x:+.3f}' for x in m[:,0]),'| e',' '.join(f'{x:+.4f}' for x in m[:,1]),'| typical error d %.3f e %.4f'%(e[3:,0].mean(),e[3:,1].mean()),'| <cos2psi>',' '.join(f'{x:+.3f}' for x in m[3:,2]),'| h',' '.join(f'{x:+.3f}' for x in m[3:,3]))
if len(sys.argv)>1:                                                                          # second program and the first version, if at hand
    z=np.load(os.path.join(O,'second_seeds.npz'));Z=np.array([z[k][0]-z[k][1]*np.array([1,1,0,0,0,1,1]) for k in z.files])[:,:,:2];q,s=Z.mean(0),Z.std(0,ddof=1)/len(Z)**.5;say('second program, runs',len(Z),'d',' '.join(f'{x:+.3f}' for x in q[:,0]),'| e',' '.join(f'{x:+.4f}' for x in q[:,1]))
    import json;J=dict(d=q[:,0].tolist(),d_err=s[:,0].tolist(),e=q[:,1].tolist(),e_err=s[:,1].tolist(),runs=len(Z))
    m,e=R['wide60'];J['ours']=dict(d=m[:,0].tolist(),e=m[:,1].tolist(),d_err=e[:,0].tolist(),e_err=e[:,1].tolist())
    for (i,n),(m,e,tag,lab) in [(x,y) for y in ((*R['wide60'],'','ours (a up to 60)'),(*R['odd'],'_odd','ours with the uneven terms of the one-star field')) for x in ((0,'d'),(1,'e'))]:
        a,b=m[3:,i],q[3:,i];ea,eb=e[3:,i],s[3:,i];r=a/b;er=abs(r)*np.hypot(ea/a,eb/b);w=1/(ea**2+eb**2);k=(w*a*b).sum()/(w*b*b).sum();ke=(w*b*b).sum()**-.5;J['ratio_'+n+tag]=[r.tolist(),er.tolist(),float(k),float(ke),float((w*(a-k*b)**2).sum())];say(f'ratio {lab} / second, {n}, u>0.8:',r.round(3),'+-',er.round(3),'all bins together %.3f +- %.3f'%(k,ke),'chi2 of the shape (4)',round(J['ratio_'+n+tag][4],1))
    json.dump(J,open(os.path.join(O,'second_template.json'),'w'),indent=1)
    old=[sum(np.load(f).astype('f8') for f in sorted(glob.glob(sys.argv[1]+'/data/'+p))) for p in ('h_rar_e1_[0-9]*.npy','j_rar_[0-9]*.npy')];T0=Template(dcoef(old[0]),ecoef(old[1]));np.savez(os.path.join(O,'template_old.npz'),d=T0.raw[0],e=T0.raw[1])
z=np.load(os.path.join(O,'template_old.npz'));T0=Template(z['d'],z['e']);T=template('main');u=np.array([.85,1.02,1.6,2.3,4.4,9.])
say('frozen definition (efficient score, cubic in ln u) at u',u);say('d first version',T0.d(u).round(3),'repaired',T.d(u).round(3));say('e first version',T0.e(u).round(4),'repaired',T.e(u).round(4))
say('raw points u',UC.round(2));say('d old',z['d'].round(3));say('d new',T.raw[0].round(3));say('e old',z['e'].round(3));say('e new',T.raw[1].round(3))
np.savez(os.path.join(O,'template_new.npz'),d=T.raw[0],e=T.raw[1])
