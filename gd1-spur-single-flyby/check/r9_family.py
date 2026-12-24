"""Shares of the published family that agree with the measured motions. Measured (r5b, r5c): three pieces of the spur, statistical errors, 0.015 mas/yr added."""
import sys,glob; from r6_read import *
# place, along, error, across, error  (r5b, clean spur, no cut on motion)
ME=[(-34.,-.055,.034,.002,.014),(-31.5,-.033,.026,.005,.010),(-29.,.013,.043,.004,.020)]; SY=.015
def chi(D,AT,A):
    n=len(AT); o=A[:,9:9+5*n].reshape(-1,5,n); c=np.zeros(len(A)); nd=0; 
    for p,a,ea,b,eb in ME:
        m1=np.array([np.interp(p,AT,r) for r in o[:,2]]); m2=np.array([np.interp(p,AT,r) for r in o[:,3]]); has=(D['top']>p); t=((m1-a)**2/(ea**2+SY**2)+(m2-b)**2/(eb**2+SY**2)); c+=np.where(has,t,0); 
    return c
def go(name,files):
    A,AT=rd(files); D=names(A,AT); D['m31']=D['m1'][:,3]
    pic=np.isfinite(D['m1'][:,1])&(np.abs(D['h'][:,1]-1.0)<.45)&(np.abs(D['h'][:,3]-1.1)<.45)&(D['top']>-31.5)&(D['top']<-20); c=chi(D,AT,A); cv=pic&(np.abs(D['vr'][:,1])<1)&((np.abs(D['vr'][:,4])<1)|(D['top']<-30))
    print('##',name,': states',len(A),' spur really at the seen place (height within 0.45 deg at -33.7 and -31.5, end between -31.5 and -20):',pic.sum())
    for t,s in(('picture',pic),('picture + |dVr|<1',cv)):
        if s.sum()<10: print(t,'too few',s.sum()); continue
        print('  %-20s along at -33.7'%t,q(D['m1'][s,1]),' at -31.5',q(D['m1'][s,3]),' across at -31.5',q(D['m2'][s,3]),'| share along(-31.5)<0.05: %.4f, >0.1: %.3f'%((D['m1'][s,3]<.05).mean(),(D['m1'][s,3]>.1).mean()),'| chi2(6)<12.6 (2 sigma): %.4f  <20 (3 sigma): %.4f'%((c[s]<12.6).mean(),(c[s]<20.).mean()))
    w=cv&(c<20) if (cv&(c<20)).sum()>5 else pic&(c<20); print('  agree with everything:',w.sum()); 
    if w.sum()>0: print('   T',q(D['T'][w]),'b',q(D['b'][w],'%.0f'),'V',q(D['V'][w],'%.0f'),'logM',q(D['lM'][w],'%.1f'),'rs',q(D['rs'][w],'%.1f'),'lnL',q(D['L'][w],'%.1f'),'dist pc at -31.5',q(D['dd'][w,3],'%.0f'),'dvr at -35,-31.5,-30',*[q(D['vr'][w,i],'%.1f') for i in(0,3,4)])
    return A,AT,D,pic,cv,c
if __name__=='__main__':
    for n in('log19','modmw','modlog'):
        f=sorted(glob.glob(C+'/chain_%s_*.npz'%n)); 
        if f:
            for g in f: go(n+' '+g[-6:-4],[g])
            if len(f)>1: go(n+' all',f)
