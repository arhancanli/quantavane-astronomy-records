import io,contextlib,glob,sys
with contextlib.redirect_stdout(io.StringIO()):
    from r9_family import *
for n in ('log19','modmw','modlog'):
    fl=sorted(glob.glob(C+'/chain_%s_*.npz'%n))
    if not fl: continue
    A,AT,D,pic,cv,c=go(n,fl)
    for i in(1,3):
        s=pic&np.isfinite(D['m1'][:,i])&(D['top']>AT[i]+.3)&(np.abs(D['dd'][:,i])<700); x,y,z=D['dd'][s,i],D['m1'][s,i],D['m2'][s,i]; p=np.polyfit(x,y,1); r=y-np.polyval(p,x); g=np.abs(r)<4*np.std(r); p=np.polyfit(x[g],y[g],1); r=(y-np.polyval(p,x))[g]; p2=np.polyfit(x[g],z[g],1); r2=(z-np.polyval(p2,x))[g]
        print(n,'phi1 %.1f'%AT[i],'along = %+.3f %+.3f per 100 pc, scatter %.3f'%(p[1],p[0]*100,r.std()),'| across = %+.3f %+.3f per 100 pc, scatter %.3f'%(p2[1],p2[0]*100,r2.std()),'| dist q',q(D['dd'][cv,i],'%.0f')); m,e={1:(-.055,.034),3:(-.033,.026)}[i]; print('    measured along',m,'-> spur minus stream distance %.0f +- %.0f pc'%((m-p[1])/p[0],np.sqrt(e**2+.015**2+r.std()**2)/abs(p[0])))
        if i==3: print('    all pieces together (-0.028 +- 0.014 +- 0.015): %.0f +- %.0f pc'%((-.028-p[1])/p[0],np.sqrt(.014**2+.015**2+r.std()**2)/abs(p[0])))
