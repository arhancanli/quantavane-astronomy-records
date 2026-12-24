"""Referee program. Survey reach measured from the discoveries themselves: hazard per day h(V,rate) x g(elongation) x d(dec),
fitted so that a synthetic near-Earth population gives the real 2025-26 discoveries cell by cell. No survey parameters are assumed."""
import numpy as np,json,re,sys,time
t0=time.time(); K=0.01720209895; GM=K*K; ob=np.radians(23.4392911)
rows=json.load(open(sys.argv[1]+'/data/neo.json'))['data']
def kep(M,e,it=30):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+.85*e*np.sign(M)
    for _ in range(it): E=E-np.clip((E-e*np.sin(E)-M)/(1-e*np.cos(E)),-.8,.8)
    return E
def frame(i,O,w):
    cO,sO,cw,sw,ci,si=np.cos(O),np.sin(O),np.cos(w),np.sin(w),np.cos(i),np.sin(i)
    return np.stack([cO*cw-sO*sw*ci,sO*cw+cO*sw*ci,sw*si],1),np.stack([-cO*sw-sO*cw*ci,-sO*sw+cO*cw*ci,cw*si],1)
PL=dict(E=(1.00000261,-.00001562*0+.01671123,-.00001531,100.46457166,35999.37244981,102.93768193,0.,3.00349e-6+3.694e-8),V=(.72333566,.00677672,3.39467605,181.97909950,58517.81538729,131.60246718,76.67984255,2.4478e-6),
 J=(5.20288700,.04838624,1.30439695,34.39644051,3034.74612775,14.72847983,100.47390909,9.5479e-4),S=(9.53667594,.05386179,2.48599187,49.95424423,1222.49362201,92.59887831,113.66242448,2.8588e-4),M=(1.52371034,.09339410,1.84969142,-4.55343205,19140.30268499,-23.94362959,49.55953891,3.2271e-7))
def planet(p,jd):
    a,e,i,L,Ld,wb,O,_=PL[p]; T=(np.atleast_1d(jd)-2451545.)/36525; M=np.radians(L+Ld*T-wb); E=kep(M,e*np.ones_like(M),8); P,Q=frame(*[np.atleast_1d(np.radians(x)) for x in (i,O,wb-O)])
    return (a*(np.cos(E)-e))[:,None]*P+(a*np.sqrt(1-e*e)*np.sin(E))[:,None]*Q
def light(r,D,R):
    c=np.clip((r*r+D*D-R*R)/(2*r*D),-1,1); t=np.tan(np.arccos(c)/2); return 5*np.log10(r*D)-2.5*np.log10(np.maximum(.85*np.exp(-3.33*t**.63)+.15*np.exp(-1.87*t**1.22),1e-9))
def look(X,Vv,H,jd):
    "V, rate (deg/day, topocentric motion of the Earth's centre), elongation, declination, Delta"
    E=planet('E',jd); Ev=(planet('E',np.asarray(jd)+.05)-planet('E',np.asarray(jd)-.05))/.1; g=X-E; D=np.linalg.norm(g,axis=1); r=np.linalg.norm(X,axis=1); R=np.linalg.norm(E,axis=1)
    u=g/D[:,None]; dv=Vv-Ev; vt=dv-(dv*u).sum(1)[:,None]*u; om=np.degrees(np.linalg.norm(vt,axis=1)/D); el=np.degrees(np.arccos(np.clip(-(u*E).sum(1)/R,-1,1)))
    dec=np.degrees(np.arcsin(np.clip(u[:,1]*np.sin(ob)+u[:,2]*np.cos(ob),-1,1))); return H+light(r,D,R),om,el,dec,D
VB=np.array([10,17,18,18.5,19,19.5,20,20.5,21,21.5,22,22.5]); OB=np.array([0,.25,.5,1,2,4,8,16,40]); EB=np.array([45,60,75,90,110,135,180.1]); DB=np.array([-90,-45,-25,0,25,50,90])
nv,no,ne,nd=len(VB)-1,len(OB)-1,len(EB)-1,len(DB)-1
def cells(V,om,el,dec):
    ok=(V<VB[-1])&(V>VB[0])&(om<OB[-1])&(el>EB[0]); f=lambda x,B:np.clip(np.searchsorted(B,x,side='right')-1,0,len(B)-2); return ok,f(V,VB)*no+f(om,OB),f(el,EB),f(dec,DB)
def real():
    "true sky circumstances on the first night of the 2025.0-2026.9 discoveries; orbits carried back with five planets"
    R=[]; yr=[]
    for n,e,a,i,O,w,M,ep,H,fo,cc,arc in rows:
        m=re.search(r'\b([12]\d{3}) ([A-HJ-Y])[A-Z]',n)
        if not m or not H: continue
        y=int(m.group(1)); yr.append((y,float(H)))
        if y<2025 or not e or not fo: continue
        k='ABCDEFGHJKLMNOPQRSTUVWXY'.index(m.group(2)); start=np.datetime64('%d-%02d-%02d'%(y,k//2+1,1+15*(k%2))); fd=np.datetime64(fo); lag=(start-fd).astype(int)
        R.append((float(e),float(a),np.radians(float(i)),np.radians(float(O)),np.radians(float(w)),np.radians(float(M)),float(ep),float(H),(fd-np.datetime64('2000-01-01')).astype(int)+2451544.5+.4,-16<=lag<=6))
    R=np.array(R); yr=np.array(yr); e,a,i,O,w,M,ep,H,jd,good=R.T; n=K/a**1.5; E=kep(M,e); P,Q=frame(i,O,w); rr=a*(1-e*np.cos(E))
    X=(a*(np.cos(E)-e))[:,None]*P+(a*np.sqrt(1-e*e)*np.sin(E))[:,None]*Q; V=(-a*a*n/rr*np.sin(E))[:,None]*P+(a*a*n/rr*np.sqrt(1-e*e)*np.cos(E))[:,None]*Q
    def acc(X,t):
        A=-GM*X/(X*X).sum(1)[:,None]**1.5
        for p in PL:
            pp=planet(p,t); d=pp-X; A+=GM*PL[p][7]*(d/((d*d).sum(1)+1e-9)[:,None]**1.5-pp/(pp*pp).sum(1)[:,None]**1.5)
        return A
    N=700; h=(jd-ep)/N; t=ep.copy(); H1=h[:,None]
    for _ in range(N):   # leapfrog, steps of about half a day
        X=X+V*H1/2; V=V+acc(X,t+h/2)*H1; X=X+V*H1/2; t=t+h
    return yr,H,good>0,look(X,V,H,jd),jd
if __name__=='__main__':
    yr,H,good,L,jd=real(); V,om,el,dec,D=L; ok,c1,ce,cd=cells(V,om,el,dec); s=good&ok&(jd>2460676)
    print('NEA designated 2025-26:',len(H),'first night within the designation half month:',int(good.sum()),'inside the cells:',int(s.sum()),'V quartiles',np.round(np.percentile(V[good],[5,25,50,75,95]),1),'V>22.5:',int((V[good]>22.5).sum()),'%.0f s'%(time.time()-t0))
    for lo,hi in ((17,19),(19,20),(20,21),(21,22),(22,23),(23,24),(24,25),(25,26),(26,28),(28,31)):
        k=(H>=lo)&(H<hi); q=k&s; print('H %d-%d all %d used %d | V med %.1f rate med %.2f Delta med %.3f elong med %.0f'%(lo,hi,k.sum(),q.sum(),*[np.median(x[q]) if q.any() else 0 for x in (V,om,D,el)]))
    ys={y:[int(((yr[:,0]==y)&(yr[:,1]>=a)&(yr[:,1]<b)).sum()) for a,b in ((19,21),(21,23),(23,25),(25,32))] for y in range(2010,2027)}; print('designated a year, H 19-21, 21-23, 23-25, 25+:',ys)
    np.savez(sys.argv[1]+'/data/real.npz',H=H,good=good,V=V,om=om,el=el,dec=dec,D=D,jd=jd,ys=np.array([[y]+v for y,v in ys.items()]))
