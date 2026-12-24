src=open('h_swing.py').read().split("base=fit(")[0]; exec(src)
bad=(np.abs(T-2473.555)<.01)&(V['cb']=='bjg'); g=~bad; c0=chi(np.where(np.arange(len(T))==0,1e-9,0.),g)[2]; H=[]
for s in(-1.5,-1,-.5,0,.25,.5,.75,.9,1,1.1,1.25,1.5,1.75,2):
    r=[]
    for d in P4: D=anchored(d,s); M=dips(D,T,swing=s); r.append((*chi(M,g),tmin(D,4413.8 if s>.2 else 4414.1,swing=s)))
    r=np.mean(r,0); H.append((s,(r[3]-4413.5)*24,c0-r[2],r[0]/r[1])); print('swing %+.2f Jan %.1f h gain %.1f, %.1f sigma'%H[-1],flush=True)
P4=[pars(np.load('top_%s.npz'%v)['X'][0]) for v in('1','1cut','1ld','1lin')]; f=lambda s:np.mean([dips(d,T,dT=s) for d in P4],0); a=fit(V,f(0.),g); sh=np.load('shifts.npz')['sh']; z=np.array([(lambda q:q[0]/q[1])(fit(V,f(s),g)[:2]) for s in sh]); print('bad frame out: true %.2f, %d wrong clocks sd %.2f max %.2f -> %.1f'%(a[0]/a[1],len(z),z.std(),z.max(),a[0]/a[1]/z.std())); np.savez('final.npz',H=np.array(H),sh=sh,z=z,true=a[0]/a[1]); print('END')
