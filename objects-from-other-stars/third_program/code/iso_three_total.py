"""The three known objects against the chances of the separate check (last-seen dates). Added: what the summed chance could have reached over the whole passage.
If an object is found at all, its summed chance at the find follows an exponential law cut off at that total; the mean is then below 1. argv: folder of the release (holds separate_check, third_program)"""
import sys,json,numpy as np; B=sys.argv[1]; sys.path.insert(0,B+'/separate_check/code'); import c4_recur as R
OBJ={'1I':(.25592,1.20113,122.74,24.597,241.811,2458006.01,22.08,'2017-10-19',0),'2I':(2.00662,3.3565,44.053,308.15,209.12,2458826.05,12.8,'2019-08-30',1),'3I':(1.3565,6.139,175.11,322.16,128.01,2460977.98,12.5,'2025-07-01',1)}
def path(q,e,i,O,w,tp,jd):
    "place on a hyperbola, own solution of the equation of motion by bisection"
    a=q/(e-1); M=R.K/a**1.5*(np.asarray(jd)-tp); lo=np.full_like(M,-12.); hi=np.full_like(M,12.)
    for _ in range(70): m=(lo+hi)/2; up=e*np.sinh(m)-m<M; lo=np.where(up,m,lo); hi=np.where(up,hi,m)
    F=(lo+hi)/2; r=a*(e*np.cosh(F)-1); nu=2*np.arctan(np.sqrt((e+1)/(e-1))*np.tanh(F/2)); i,O,u=np.radians(i),np.radians(O),np.radians(w)+nu; return np.array([r*(np.cos(O)*np.cos(u)-np.sin(O)*np.sin(u)*np.cos(i)),r*(np.sin(O)*np.cos(u)+np.cos(O)*np.sin(u)*np.cos(i)),r*np.sin(u)*np.sin(i)])
z=np.load(B+'/separate_check/data/recur.npz'); yf=json.load(open(B+'/third_program/data/yearfactors.json')); F=json.load(open(B+'/separate_check/data/reach_recur.json'))['F']; out={}
for nm,(q,e,i,O,w,tp,H,found,act) in OBJ.items():
    J=(np.datetime64(found)-np.datetime64('2000-01-01')).astype(int)+2451544.5; d=np.arange(J-900,J+900,1.)+.4; X=path(q,e,i,O,w,tp,d); V_=path(q,e,i,O,w,tp,d+.5)-path(q,e,i,O,w,tp,d-.5); V,om,el,dec,D,r=R.sky(*X,*V_,H,d)
    if act: V=H+5*np.log10(r*D)+.04*np.degrees(np.arccos(np.clip((r*r+D*D-1)/(2*r*D),-1,1)))
    ok,c1,ce,cd=R.cell(V,om,el,dec); x=np.where(ok,z['a'][c1]*z['g'][ce]*z['d'][cd],0)*yf[found[:4]]; out[nm]=(float(x[d<=J+.5].sum()),float(x.sum())); print(nm,'V at the find %.1f, brightest %.1f'%(V[900],V.min()),'| summed chance (f = 1) to the find %.2f, over the whole passage %.2f'%out[nm])
cut=lambda t:1-t*np.exp(-t)/(1-np.exp(-t)); res=dict(f_fast=F['fast'],f_all=F['all'])
for k,f in F.items():
    a=[f*out[n][0] for n in OBJ]; t=[f*out[n][1] for n in OBJ]; m=[cut(v) for v in t]; res[k]=dict(at_find=a,whole=t,expected=m); print('f = %.2f (%s): at the find'%(f,k),np.round(a,2),'sum %.2f'%sum(a),'| whole passage',np.round(t,2),'| mean expected for an object that is found',np.round(m,2),'sum %.2f'%sum(m),'| chance that 1I is found at all %.2f'%(1-np.exp(-t[0])))
    rng=np.random.default_rng(1); s=np.sum([-np.log(1-rng.random(200000)*(1-np.exp(-v))) for v in t],0); res[k]['range68']=[float(v) for v in np.percentile(s,[16,84])]; res[k]['below']=float((s<sum(a)).mean()); print('   68 per cent of such trios have a sum between %.1f and %.1f; share below the real one %.2f'%(*res[k]['range68'],res[k]['below']))
g=np.exp(np.linspace(np.log(.02),np.log(5),400)); L=[sum(np.log(f*1.)-f*out[n][0]-np.log(1-np.exp(-f*out[n][1])) for n in OBJ) for f in g]; res['f_best_cut']=float(g[int(np.argmax(L))]); print('best f from the three with the cut-off: %.2f'%res['f_best_cut'],'values within half a unit of ln likelihood %.2f to %.2f'%(g[np.array(L)>max(L)-.5].min(),g[np.array(L)>max(L)-.5].max())); res['f_range']=[float(g[np.array(L)>max(L)-.5].min()),float(g[np.array(L)>max(L)-.5].max())]
json.dump(res,open(B+'/third_program/data/three_objects.json','w')); print('RESULT three total done')
