exec(open('code/core.py').read()); rng=np.random.default_rng(5)
J18=Time('2018-07-01').jd; J21=Time('2021-08-20').jd
for lab,ix in (('to Jul 2018',finds(before=J18)),('to Aug 2021',finds(before=J21)),('to 2018, V>24',[k for k in finds(before=J18) if FV[k]>24]),('all',finds()),('2025-26',[k for k in finds() if FN[k][:4] in('2025','2026')])):
    print('%-14s n=%d ecl. longitude per 30 deg'%(lab,len(ix)),np.histogram(np.degrees(FL[ix]),bins=12,range=(-180,180))[0],'(from -180)')
print('mean |lat|',np.degrees(np.abs(FB[finds()])).mean())
# old definition check: distance from the origin and from the bias mean without covariance
for nm,bf in ((OLD,J21),(B19,J18)):
    obs=[];sim=np.zeros((200000,4))
    for n in nm:
        o=BY[n]; v,O=real(o); e=o['el'][1]; obs.append(xypq(e,o['el'][2],v[0],O[0])); c=cloud(o,finds(before=bf,excl=n),rng,n=20000,fixi=False); j=rng.integers(0,20000,200000); sim+=xypq(e,c[2][j],c[0][j,0],c[1][j,0]).T/len(nm)
        if nm is OLD: h=np.histogram(np.degrees(c[0][:,0]),bins=12,range=(0,360))[0]/200; print(n,'V=%.1f'%o['V'],'bias per 30 deg of varpi, percent',np.round(h,1))
    ob=np.mean(obs,0); mu=sim.mean(0); print('origin %.4f'%(np.linalg.norm(sim,axis=1)>=np.linalg.norm(ob)).mean(),'from mean, no covariance %.4f'%(np.linalg.norm(sim-mu,axis=1)>=np.linalg.norm(ob-mu)).mean())
