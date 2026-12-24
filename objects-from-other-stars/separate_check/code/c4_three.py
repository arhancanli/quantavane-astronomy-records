"""The three known objects as a test of the chances: brightness, speed, elongation of 1I, 2I, 3I before they were found; summed chance until the find must look like an exponential number of mean 1.
Orbits JPL (rounded). Total brightness: 1I H 22.08 inert; 2I and 3I from published early photometry, V = Hv + 5 log(r D) + 0.04 a. argv: the folder of this release"""
import sys,json,numpy as np; B=sys.argv[1]; sys.path.insert(0,B+'/separate_check/code'); import c4_recur as R; K=R.K
def hyp(q,e,i,O,w,tp,jd):
    a=q/(e-1); M=K/a**1.5*(jd-tp); F=np.arcsinh(M/e)
    for _ in range(60): F=F-(e*np.sinh(F)-F-M)/(e*np.cosh(F)-1)
    x,y=a*(e-np.cosh(F)),a*np.sqrt(e*e-1)*np.sinh(F); i,O,w=map(np.radians,(i,O,w)); cO,sO,cw,sw,ci,si=np.cos(O),np.sin(O),np.cos(w),np.sin(w),np.cos(i),np.sin(i); return np.array([(cO*cw-sO*sw*ci)*x+(-cO*sw-sO*cw*ci)*y,(sO*cw+cO*sw*ci)*x+(-sO*sw+cO*cw*ci)*y,sw*si*x+cw*si*y])
OBJ={'1I':(.25592,1.20113,122.74,24.597,241.811,2458006.01,22.08,'2017-10-19',0),'2I':(2.00662,3.3565,44.053,308.15,209.12,2458826.05,12.8,'2019-08-30',1),'3I':(1.3565,6.139,175.11,322.16,128.01,2460977.98,12.5,'2025-07-01',1)}
z=np.load(B+'/separate_check/data/recur.npz'); T={'known asteroids, f=1':(z['a'],z['g'],z['d'])}
try:
    q=np.load(B+'/separate_check/data/lane_tables.npz'); T.update({'lane '+k:tuple(q['%s_%d'%(k,j)] for j in range(3)) for k in ('fast_19-22','fast_20-23','fast_22-25','all_19-22','all_22-28')})
    def mono(a):
        a=a.reshape(R.nv,R.no).copy()
        for v in range(R.nv-2,-1,-1): a[v]=np.maximum(a[v],a[v+1])
        return a.ravel()
    T={k:((mono(v[0]),)+v[1:] if 'lane' in k else v) for k,v in T.items()}
except FileNotFoundError: print('lane tables not there yet')
yf=json.load(open(B+'/third_program/data/yearfactors.json')); print('yearfactors',{k:round(v,2) for k,v in yf.items() if k in ('2017','2019','2025')})
for nm,(qq,e,i,O,w,tp,H,found,act) in OBJ.items():
    J=(np.datetime64(found)-np.datetime64('2000-01-01')).astype(int)+2451544.5; days=np.arange(J-900,J+1,1.)+.4; X=hyp(qq,e,i,O,w,tp,days); V_=(hyp(qq,e,i,O,w,tp,days+.5)-hyp(qq,e,i,O,w,tp,days-.5)); V,om,el,dec,D,r=R.sky(*X,*V_,H,days)
    if act: al=np.degrees(np.arccos(np.clip((r*r+D*D-1)/(2*r*D),-1,1))); V=H+5*np.log10(r*D)+.04*al
    ex,ey,_=R.earth(days); g=X-np.array([ex,ey,0*ex]); u=g/D; eq=np.array([u[0],u[1]*np.cos(R.ob)-u[2]*np.sin(R.ob),u[1]*np.sin(R.ob)+u[2]*np.cos(R.ob)]); gp=np.array([-.8676661490,-.1980763734,.4559837762]); b=np.degrees(np.arcsin(gp@eq))
    ok,c1,ce,cd=R.cell(V,om,el,dec); print('==',nm,'V, speed, elongation, dec, r, galactic latitude at 300,120,60,40,20,10,5,0 days before:',[(round(V[-1-k],1),round(om[-1-k],2),int(el[-1-k]),int(dec[-1-k]),round(r[-1-k],1),int(b[-1-k])) for k in (300,120,60,40,20,10,5,0)])
    for k,h in T.items(): x=np.where(ok,h[0][c1]*h[1][ce]*h[2][cd],0)*yf[found[:4]]; print('   %-28s summed chance to the find %.2f (last 30 days %.2f), chance to be found that late or later %.3f'%(k,x.sum(),x[-31:].sum(),np.exp(-x.sum())))
print('RESULT three done')
