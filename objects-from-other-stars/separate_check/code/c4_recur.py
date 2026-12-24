"""Fourth check, program A. Detection chance per day of ALL surveys, from the date each numbered near-Earth asteroid was last observed
(first_obs + data_arc of the JPL list). Backward recurrence: chance density of 'last seen at t, not since' = h(t) exp(-integral of h from t to today).
No population, no survey limits, no discoveries, no history needed. argv: the folder of this release"""
import sys,json,re,numpy as np; B=sys.argv[1]; K=0.01720209895; ob=np.radians(23.4392911)
VB=np.array([10,17,18,18.5,19,19.5,20,20.5,21,21.5,22,22.5]); OB=np.array([0,.25,.5,1,2,4,8,16,40]); EB=np.array([45,60,75,90,110,135,180.1]); DB=np.array([-90,-45,-25,0,25,50,90]); nv,no,ne,nd=11,8,6,6
def kep(M,e):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(40): E=E-np.clip((E-e*np.sin(E)-M)/(1-e*np.cos(E)),-.5,.5)
    return E
def earth(jd):
    n=np.asarray(jd)-2451545.; g=np.radians(357.528+.9856003*n); L=np.radians(280.460+.9856474*n)+np.radians(1.915)*np.sin(g)+np.radians(.02)*np.sin(2*g)-np.radians(3.8e-5*n)*0; R=1.00014-.01671*np.cos(g)-.00014*np.cos(2*g); return -R*np.cos(L),-R*np.sin(L),R
def sky(x,y,z,vx,vy,vz,H,jd):
    ex,ey,R=earth(jd); a,b,_=earth(np.asarray(jd)+.5); c,d,_=earth(np.asarray(jd)-.5); evx,evy=a-c,b-d; gx,gy,gz=x-ex,y-ey,z; D=np.sqrt(gx*gx+gy*gy+gz*gz); r=np.sqrt(x*x+y*y+z*z); ux,uy,uz=gx/D,gy/D,gz/D
    wx,wy,wz=vx-evx,vy-evy,vz; s=wx*ux+wy*uy+wz*uz; om=np.degrees(np.sqrt(np.maximum(wx*wx+wy*wy+wz*wz-s*s,0))/D); el=np.degrees(np.arccos(np.clip(-(ux*ex+uy*ey)/R,-1,1))); dec=np.degrees(np.arcsin(np.clip(uy*np.sin(ob)+uz*np.cos(ob),-1,1)))
    ca=np.clip((r*r+D*D-R*R)/(2*r*D),-1,1); t=np.tan(np.arccos(ca)/2); V=H+5*np.log10(r*D)-2.5*np.log10(np.maximum(.85*np.exp(-3.33*t**.63)+.15*np.exp(-1.87*t**1.22),1e-9)); return V,om,el,dec,D,r
def cell(V,om,el,dec):
    f=lambda x,b:np.clip(np.searchsorted(b,x,side='right')-1,0,len(b)-2); ok=(V>10)&(V<22.5)&(om<40)&(el>45); return ok,f(V,VB)*no+f(om,OB),f(el,EB),f(dec,DB)
def fit(ev,ex,it=200):
    "ev,ex: lists of (c1,ce,cd) index arrays of events and of exposure days"
    a=np.full(nv*no,.05); g=np.ones(ne); d=np.ones(nd); n1=np.bincount(ev[0],minlength=nv*no).astype(float); n2=np.bincount(ev[1],minlength=ne); n3=np.bincount(ev[2],minlength=nd); T=np.zeros((nv*no,ne,nd)); np.add.at(T,ex,1.)
    for _ in range(it): a=(n1+.02)/(np.einsum('ijk,j,k->i',T,g,d)+.4); g=(n2+.02)/(np.einsum('ijk,i,k->j',T,a,d)+.02); g/=g[-1]; d=(n3+.02)/(np.einsum('ijk,i,j->k',T,a,g)+.02)
    return a,g,d,T.sum((1,2)),n1
if __name__=="__main__":
    rows=json.load(open(B+'/first_and_second_program/check2/data/neo.json'))['data']; A=[]
    for r in rows:
        m=re.match(r'\s*(\d+)\s',r[0])
        if not m or not r[8] or not r[11]: continue
        l=np.datetime64(r[9])+np.timedelta64(int(r[11]),'D'); A.append([int(m.group(1))]+[float(x) for x in (r[1],r[2],r[3],r[4],r[5],r[6],r[7],r[8])]+[(l-np.datetime64('2000-01-01')).astype(int)+2451544.5])
    A=np.array(A); print('numbered near-Earth asteroids',len(A),'highest number',int(A[:,0].max())); T1=2461397.5   # 24 Dec 2026
    print('days since the last observation, all numbered with H<17.5: percentiles 0 1 5 10 25 50',np.percentile(T1-A[A[:,8]<17.5,9],[0,1,5,10,25,50]).round(0))
    s=(A[:,0]<620000)&(A[:,8]>14)&(A[:,8]<22.8); A=A[s]; num,e,a,i,O,w,M,ep,H,tl=A.T; i,O,w,M=map(np.radians,(i,O,w,M)); print('used: numbered before about 2023, H 14 to 22.8:',len(A),'H quartiles',np.percentile(H,[5,25,50,75,95]))
    cO,sO,cw,sw,ci,si=np.cos(O),np.sin(O),np.cos(w),np.sin(w),np.cos(i),np.sin(i); P=(cO*cw-sO*sw*ci,sO*cw+cO*sw*ci,sw*si); Q=(-cO*sw-sO*cw*ci,-sO*sw+cO*cw*ci,cw*si); n=K/a**1.5; b=np.sqrt(1-e*e)
    def state(jd,k):
        E=kep(M[k]+n[k]*(jd-ep[k]),e[k]); c,s_=np.cos(E),np.sin(E); u,v=a[k]*(c-e[k]),a[k]*b[k]*s_; rd=a[k]*n[k]/(1-e[k]*c); p,q=-rd*s_,rd*b[k]*c; return [P[j][k]*u+Q[j][k]*v for j in range(3)]+[P[j][k]*p+Q[j][k]*q for j in range(3)]
    W0=T1-730; end=float(sys.argv[2]) if len(sys.argv)>2 else T1; ev=[];ex=[]; evx=[]; exx=[]; alive=np.ones(len(A),bool); vis=np.zeros(len(A))
    for jd in np.arange(end-1,W0-1,-1.):   # backwards in time; objects seen after 'end' are left out
        k=np.nonzero(tl<end)[0]; k=k[tl[k]<=jd]; S=sky(*state(jd+.4,k),H[k],jd+.4); ok,c1,ce,cd=cell(*S[:4]); q=np.nonzero(ok)[0]; ex.append(np.stack([c1[q],ce[q],cd[q]])); f=tl[k]==jd; g=np.nonzero(ok&f)[0]; ev.append(np.stack([c1[g],ce[g],cd[g]])); vis[k[f&~ok]]=-1; vis[k[f&ok]]=1
    ev=np.concatenate(ev,1); ex=np.concatenate(ex,1); print('last observations in the window: inside the cells',int((vis==1).sum()),'outside (fainter than 22.5 or close to the Sun)',int((vis==-1).sum()),'exposure days',ex.shape[1])
    a_,g_,d_,T_,n_=fit(tuple(ev),tuple(ex)); np.savez(B+'/separate_check/data/recur%s.npz'%('' if end==T1 else '_early'),a=a_,g=g_,d=d_,T=T_,n=n_)
    print('chance per day by V (rows) and speed (columns',OB.tolist(),'), reference elongation >135'); 
    for v in range(nv): print('  V %.1f-%.1f'%(VB[v],VB[v+1]),' '.join('%6.3f(%d)'%(a_[v*no+o]*np.average(d_[2:5]),n_[v*no+o]) for o in range(no)))
    print('elongation',np.round(g_,2),'declination',np.round(d_,2)); print('RESULT recur done')
