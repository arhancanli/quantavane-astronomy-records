from r2phot import *; Z=np.load('M_star.npz'); M=Z['M']; S=frames('star',M); V=visits(S,M); T=V['t']; bad=(np.abs(T-2473.555)<.01)&(V['cb']=='bjg'); two=bad|((np.abs(T-3870.583)<.01))
q0=(V['M']<-.002)
def rep(n,sel,V=V,M=None): A,e,B,c,_,_=fit(V,M,sel); m=V['M'] if M is None else M; print('%-44s A %.2f+-%.2f (%.1f) n in dip %d'%(n,A,e,A/e,(sel&(m<-.002)).sum())); return A,e
al=np.ones(len(T),bool); inn=lambda x:x
rep('all',al); rep('without 2473.555 bj (quality 192, one frame)',~bad); rep('without both nights 2473.555 and 3870.58',~two); rep('without the TESS dip night 3094.7',~(np.abs(T-3094.7)<.6)); rep('without both and without TESS night',~two&~(np.abs(T-3094.7)<.6)); rep('only quality 0/256 visits, n>=2',V['n']>=2)
for b in 'Vg': rep('band '+b,np.char.endswith(V['cb'],b))
for c in np.unique(V['cb']):
    if (q0&(V['cb']==c)).sum(): rep('camera '+c,V['cb']==c)
for a,b,n in((-300,1400,'2014 to Sep 2018'),(1400,3000,'2018 to 2022'),(3000,4500,'2023 to 2026')): rep(n,(T>a)&(T<b))
rep('nights far from any ordinary eclipse (|phi|>0.2)',np.abs(inph(T))>.2)
# ordinary eclipses, clock of the photometry
j=np.abs(inph(T))<.35; best=[]
for d in np.arange(-.02,.0201,.001): o=ordinary(T-d); A,e,_,c,r,_=fit(dict(V,M=o*1.),None,al,ord_free=False); best.append((d,(r@r),A))
b=np.array(best); i=b[:,1].argmin(); g=b[b[:,1]<b[i,1]+1.2]; print('clock of ASAS-SN from the ordinary eclipses: offset %.3f d (%.3f..%.3f), size %.2f'%(b[i,0],g[0,0],g[-1,0],b[i,2]))
# wrong clocks, four best samples of the published chains
P4=[pars(np.load('top_%s.npz'%v)['X'][0]) for v in('1','1cut','1ld','1lin')]
def Mc(t,**k): return np.mean([dips(d,t,**k) for d in P4],0)
M4=Mc(T); A,e=rep('mean of 4 best samples',al,M=M4); sh=np.arange(1.2,76.5,.3); sh=sh[(np.abs(sh-38.8)>1.2)]; R=[]
for s in sh: m=Mc(T,dT=s); R.append((*fit(V,m)[:2],(m<-.002).sum()))
R=np.array(R); z=R[:,0]/R[:,1]; o=np.argsort(-z)[:6]; print('wrong clocks',len(z),'mean %.2f sd %.2f max %.2f min %.2f'%(z.mean(),z.std(),z.max(),z.min()),'robust sd %.2f'%(1.4826*np.median(np.abs(z-np.median(z)))),'top',[(round(sh[x],1),round(z[x],1),round(R[x,0],2),int(R[x,2])) for x in o]); np.savez('shifts.npz',sh=sh,z=z,true=A/e)
print('significance after real noise: %.1f; A spread of wrong clocks sd %.2f'%(A/e/z.std(),R[:,0].std()))
# without the two nights
z2=np.array([ (lambda q:q[0]/q[1])(fit(V,Mc(T,dT=s),~two)[:2]) for s in sh[::3]]); a=fit(V,M4,~two)[:2]; print('same without both deep nights: true %.1f, wrong clocks sd %.2f max %.2f -> %.1f'%(a[0]/a[1],z2.std(),z2.max(),a[0]/a[1]/z2.std()))
# direction and precession variants
for n,k in (('pair turns backward, clock kept',dict(turn=-1)),('no swing at all',dict(swing=0.)),('no precession (orbit as at BTJD 3600)',dict(prec=False)),('front dips only',dict(both=False)),('V light: limb darkening .45 .25',dict(u=(.45,.25))),('g light: .60 .17',dict(u=(.60,.17)))): rep(n,al,M=Mc(T,**k))
print('comparison stars, same program:'); 
for n in('comp0','comp1','comp2','comp3'):
    s=frames(n); m=Mc(s['t']); v=visits(s,m); a=fit(v); nb=~(np.abs(v['t']-2473.555)<.01); b=fit(v,sel=nb); zz=[]
    for x in sh[::4]: q=fit(v,Mc(v['t'],dT=x)); zz.append(q[0]/q[1])
    print('  %s A %.2f+-%.2f (%.1f) B %.2f+-%.2f, wrong clocks sd %.2f, without 2473.555: %.1f'%(n,a[0],a[1],a[0]/a[1],*a[2],np.std(zz),b[0]/b[1]))
