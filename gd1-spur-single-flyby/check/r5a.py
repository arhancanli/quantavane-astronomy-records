from r5_data import *; D,T,k=setup(); print('stars',len(D['p1']),'main-stream stars used',k.sum(),'width: ',np.std(D['d'][k&(D['p1']>-32)]).round(3))
x=np.array([-36,-33,-30,-27.]); print('phi2 track',np.polyval(T[0],x).round(3),'mu1',np.polyval(T[1],x).round(3),'mu2',np.polyval(T[2],x).round(3))
f=D['full']; print('stars of the fresh pull (no cut on motion):',f.sum())
near=(np.abs(D['a'])<.35)&(np.abs(D['b'])<.25)
for lo,hi in((-36.5,-35),(-35,-33.5),(-33.5,-32),(-32,-30),(-30,-28),(-28,-26.5)):
    s=(D['p1']>lo)&(D['p1']<hi)&near; print(lo,hi,np.histogram(D['d'][s],np.arange(-.8,2.21,.2))[0])
