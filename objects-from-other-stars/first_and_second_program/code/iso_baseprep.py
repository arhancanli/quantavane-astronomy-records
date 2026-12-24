"""First three years of Rubin's official simulated ten-year baseline v5.1.1 into small arrays (memory kept low)."""
import sqlite3,numpy as np
q=sqlite3.connect('file:data/baseline_v5.1.1.db?mode=ro',uri=True); cols=[r[1] for r in q.execute('pragma table_info(observations)')]; b='band' if 'band' in cols else 'filter'; t0=q.execute('select min(observationStartMJD) from observations').fetchone()[0]
C=dict(u=2.3,g=.55,r=0.,i=-.2,z=-.3,y=-.35); cur=q.execute('select fieldRA,fieldDec,observationStartMJD,%s,fiveSigmaDepth,seeingFwhmEff,visitExposureTime from observations where observationStartMJD<%f'%(b,t0+1096)); P=[]
while True:
    r=cur.fetchmany(50000)
    if not r: break
    P.append(np.array([(x[0],x[1],x[2],C.get(str(x[3])[0],9),x[4],x[5],x[6]) for x in r],np.float64))
A=np.concatenate(P); A=A[A[:,3]<9]; np.savez('data/base.npz',ra=A[:,0],dec=A[:,1],mjd=A[:,2],col=A[:,3],m5=A[:,4],see=A[:,5],texp=A[:,6]); print('baseline visits in three years',len(A),'mjd %.1f-%.1f'%(A[:,2].min(),A[:,2].max()),'r depth %.2f'%np.median(A[A[:,3]==0,4]))
