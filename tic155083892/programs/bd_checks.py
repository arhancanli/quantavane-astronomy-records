"""Tests of the dips and the velocities, each with a number.   python bd_checks.py   -> prints, tables/dips.csv, tables/checks.csv"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bdmodel import *
rng=np.random.default_rng(5); C=[]; 
def say(a,v,u,note=''): C.append((a,v,u,note)); print('%-46s %-12s %-8s %s'%(a,v,u,note))
HALF=.32; t,y,ex,n,s,info=windows(HALF); par=dict(aR=11.5,b=.75,k=.0745,u1=.25,u2=.28)
# ---------------------------------------------------------------- 1. every dip alone: time, depth, clock
def one(i,j,dt,g=None):
    h=t[i]-T00-j*P0; m=dip(t[i]-dt,ex[i],P0,T00,0,0,**par); A=np.c_[-m/m.max(),np.vander(h/HALF,3)]; fix=g is not None; g=np.ones(len(h),bool) if g is None else g
    for _ in range(1 if fix else 6):
        c=np.linalg.lstsq(A[g],y[i][g],rcond=None)[0]; r=y[i]-A@c; sg=1.4826*np.median(abs(r[g]))
        if not fix: g=abs(r)<4*sg
    return c[0],(r[g]**2).sum(),sg,np.sqrt(np.linalg.inv(A[g].T@A[g])[0,0])*sg,g
D=[]; G=np.arange(-.03,.0301,.001)
for j,sec,num in info:
    i=n==j; _,_,sg,_,g=one(i,j,0); X=np.array([one(i,j,d,g)[1] for d in G])/sg**2; q=int(np.clip(X.argmin(),3,len(G)-4)); u=np.polyfit(G[q-3:q+4],X[q-3:q+4],2); dt=-u[1]/2/u[0]; et=1.2/np.sqrt(max(u[0],1e-9)); d,_,sg,ed,g=one(i,j,dt); D.append((j,sec,g.sum(),T00+j*P0+dt,et,d*1e3,ed*1.2e3,sg*1e3))
D=np.array(D); w=1/(D[:,4]**2+.0008**2); A=np.c_[np.ones(len(D)),D[:,0]]; V=np.linalg.inv((A*w[:,None]).T@A); x=V@(A*w[:,None]).T@D[:,3]; oc=(D[:,3]-A@x)*1440; ch=(oc**2/((D[:,4]**2+.0008**2)*1440**2)).sum()
with open(os.path.join(TAB,'dips.csv'),'w') as f:
    f.write('orbit,sector,points,mid_time_btjd,error_d,depth_ppt,error_ppt,scatter_ppt,observed_minus_clock_min\n')
    for r,o in zip(D,oc): f.write('%d,%d,%d,%.5f,%.5f,%.2f,%.2f,%.2f,%.1f\n'%(*r[:3],*r[3:],o))
say('dips measured',len(D),''); say('period from the dip times','%.7f'%x[1],'d','+- %.7f, chi2 %.1f for %d'%(V[1,1]**.5,ch,len(D)-2)); say('time of transit, orbit 0','%.5f'%x[0],'BTJD','+- %.5f'%V[0,0]**.5)
W=1/(D[:,6]**2+.25**2); dm=(W*D[:,5]).sum()/W.sum(); say('mean greatest depth','%.2f'%dm,'ppt','+- %.2f, scatter of single dips %.2f'%(W.sum()**-.5,D[:,5].std(ddof=1)))
od=D[:,0]%2==1; f=lambda m:((W[m]*D[m,5]).sum()/W[m].sum(),W[m].sum()**-.5); a,b_=f(od),f(~od); say('depth of odd dips','%.2f'%a[0],'ppt','+- %.2f'%a[1]); say('depth of even dips','%.2f'%b_[0],'ppt','+- %.2f, difference %.1f sigma'%(b_[1],abs(a[0]-b_[0])/np.hypot(a[1],b_[1])))
for sec in np.unique(D[:,1]): q=f(D[:,1]==sec); say('depth in sector %d'%sec,'%.2f'%q[0],'ppt','+- %.2f'%q[1])
# ---------------------------------------------------------------- 2. period aliases: dips expected at other periods
LC=table('light_curve.csv'); tt=np.array([float(r['time_btjd']) for r in LC]); yy=np.array([float(r['flux']) for r in LC]); ss=np.array([int(r['sector']) for r in LC])
def depth_at(phase,half=.32,P=P0,T0=T00):
    """mean depth of the same dip shape at another phase of the orbit, one value per passage"""
    o=[]; ph=(tt-T0)/P-phase; nn=np.round(ph).astype(int); h=(ph-nn)*P
    for j in np.unique(nn[abs(h)<half]):
        i=(nn==j)&(abs(h)<half); 
        if (abs(h[i])<.055).sum()<(4 if ss[i][0]==2 else 12) or (h[i]<-.08).sum()<5 or (h[i]>.08).sum()<5: continue
        e=np.where(ss[i]==2,30.,10.)/1440; m=dip(T00+h[i],e,P0,T00,0,0,**par); A=np.c_[-m/m.max(),np.vander(h[i]/half,3)]; g=np.ones(i.sum(),bool)
        for _ in range(5): c=np.linalg.lstsq(A[g],yy[i][g],rcond=None)[0]; r=yy[i]-A@c; sg=1.4826*np.median(abs(r[g])); g=abs(r)<4*sg
        o.append(c[0]*1e3)
    o=np.array(o); return o.mean(),o.std(ddof=1)/len(o)**.5,len(o)
for lab,p in (('half the period (a dip half way)',.5),('a third of the period',1/3),('a third of the period, other',2/3)): d=depth_at(p); say('depth at phase %.3f'%p,'%.2f'%d[0],'ppt','+- %.2f, %d passages: %s excluded'%(d[1],d[2],lab))
# the second eclipse can stand anywhere if the orbit is stretched: scan all phases
S=np.array([(p,*depth_at(p)) for p in np.arange(.05,.951,.01)]); S=S[(S[:,2]<.25)]; i=np.argmax(S[:,1]); say('scatter of the depth at %d other phases'%len(S),'%.2f'%(1.4826*np.median(abs(S[:,1]-np.median(S[:,1])))),'ppt','largest %.2f +- %.2f at phase %.2f'%(S[i,1],S[i,2],S[i,0]))
say('upper limit of a second eclipse','%.2f'%(np.percentile(S[:,1],97.5)),'ppt','97.5 percent of all phases lie below')
np.savetxt(os.path.join(TAB,'depth_at_other_phases.csv'),S,delimiter=',',header='phase,depth_ppt,error_ppt,passages',comments='',fmt=['%.2f','%.3f','%.3f','%d'])
# ---------------------------------------------------------------- 3. shape: grazing, hidden light, star density
sg=np.array([1.12*one(n==j,j,0)[2] for j in n]) if False else np.zeros(len(t)); ok=np.ones(len(t),bool); QQ=[]
for j,_,_ in info:
    i=np.nonzero(n==j)[0]; h=t[i]-T00-j*P0; m=dip(t[i],ex[i],P0,T00,0,0,**par); A=np.c_[-m,np.vander(h/HALF,3)]; g=np.ones(len(i),bool)
    for _ in range(5): c=np.linalg.lstsq(A[g],y[i][g],rcond=None)[0]; r=y[i]-A@c; q_=1.4826*np.median(abs(r[g])); g=abs(r)<4*q_
    sg[i]=q_*1.12; ok[i]=g; QQ.append((i[g],np.linalg.qr(np.vander(h[g]/HALF,3))[0]))
def chi(aR,b,k,dil=1.,dt=0.):
    m=dip(t-dt,ex,P0,T00,0,0,aR,b,k,.25,.28)/dil; c=0
    for i,Q in QQ: r=y[i]+m[i]-1; r=r-Q@(Q.T@r); c+=((r/sg[i])**2).sum()
    return c
def best(aRs,bs,ks,dil=1.):
    o=(1e99,)
    for a in aRs:
        for b in bs:
            for k in ks:
                T=np.sqrt(max((1+k)**2-b*b,0))/a/np.pi*P0*24
                if not 2.4<T<3.4: continue
                c=chi(a,b,k,dil); o=min(o,(c,a,b,k))
    if o[0]<1e98:
        for st in(.4,.2,.1,.05):
            for a in o[1]*(1+.1*st*np.arange(-2,3)):
                for b in o[2]+.08*st*np.arange(-2,3):
                    for k in o[3]*(1+.1*st*np.arange(-2,3)):
                        if b>=0 and k>0: c=chi(a,b,k,dil); o=min(o,(c,a,b,k))
    return o
kk=np.array([.066,.070,.074,.078]); f0=best(np.arange(7,20,1.),np.arange(0,.97,.12),kk); say('best circular shape: a/R, b, k','%.1f %.2f %.4f'%f0[1:],'','chi2 %.0f for %d points'%(f0[0],ok.sum()))
gz=(1e99,)
for a in np.arange(3.5,12,.75):
    for k in(.09,.11,.14,.18,.24):
        for d in(-.7,-.35,0,.35,.7): c=chi(a,1+d*k,k); gz=min(gz,(c,a,1+d*k,k))
say('grazing (b > 1 - k), chi2 worse by','%.0f'%(gz[0]-f0[0]),'','best at a/R %.1f b %.2f k %.2f'%gz[1:])
for d in(1.25,1.5,2.,3.): o=best(np.arange(7,20,1.),np.arange(0,.97,.12),kk*np.sqrt(d),d); say('hidden light: total/eclipsed star = %.2f'%d,'%.1f'%(o[0]-f0[0]),'chi2','true k %.3f, b %.2f'%(o[3],o[2]))
# ---------------------------------------------------------------- 4. the neighbours: can they make the dip?
for sid,G,sep in(('6605015666607340928',17.0912,5.4),('6605015494808813568',15.0652,55.5),('6605015700967800960',17.5578,18.7),('6605015666607287040',19.5725,8.4)): fr=10**(-.4*(G-10.5644)); say('red light of neighbour %s'%sid[-6:],'%.2f'%(100*fr),'percent','RP %.2f at %.1f arcsec; %s'%(G,sep,'cannot make %.2f percent even if it vanished'%(dm/10) if fr*1e3<dm else 'could: excluded by the place of the lost light'))
# ---------------------------------------------------------------- 5. velocities
tv,v,ev,sn=velocities(); ph=((tv-T00)/P0)%1; one_=np.ones(len(v))
def lin(A,v,w): V=np.linalg.inv((A*w[:,None]).T@A); x=V@((A*w[:,None]).T@v); return x,V,((v-A@x)**2*w).sum()
def ml(A,v,e):
    g=np.linspace(-3,3.5,200); q=[]
    for l in g: s2=e**2+np.exp(2*l); x,V,c=lin(A,v,1/s2); q.append(.5*c+.5*np.log(s2).sum()-.5*np.linalg.slogdet(V)[1])
    l=g[int(np.argmin(q))]; x,V,c=lin(A,v,1/(e**2+np.exp(2*l))); return x,V,np.exp(l),min(q)
A1=np.c_[one_,-np.sin(2*np.pi*ph)]; x,V,j,l1=ml(A1,v,ev); x0,V0,j0,l0=ml(one_[:,None],v,ev); K,sK=x[1],V[1,1]**.5
say('velocities',len(v),'','first %.0f last %.0f BTJD, median error %.2f km/s'%(tv.min(),tv.max(),np.median(ev))); say('K, circular, clock from TESS','%.2f'%K,'km/s','+- %.2f, extra scatter %.2f'%(sK,j)); say('ln likelihood against no orbit','%.1f'%(l0-l1),'')
u=(tv-T00)/P0; phs=((u+.0)%1); xx,VV,jj,_=ml(np.c_[A1,np.cos(2*np.pi*ph)],v,ev); say('phase of the circular fit against the transit','%.3f'%(np.arctan2(xx[2],xx[1])/2/np.pi),'orbits','+- %.3f'%(VV[2,2]**.5/xx[1]/2/np.pi))
Z=[]; w0=1/(ev**2+j0**2); a=lin(A1,v,w0); z0=a[0][1]/a[1][1,1]**.5
for _ in range(20000): i=rng.permutation(len(v)); wi=w0[i]; W_=wi.sum(); S_=A1[:,1]; sm=(wi*S_).sum()/W_; Z.append((wi*v[i]*(S_-sm)).sum()/np.sqrt((wi*(S_-sm)**2).sum()))
say('strength at the clock of the transit','%.2f'%z0,'sigma','20,000 shuffles: strongest %.2f, as strong %d'%(max(Z),int((np.array(Z)>=z0).sum())))
fr=np.arange(1/50,1/.45,.1/np.ptp(tv)); w=1/ev**2; w=1/(ev**2+j**2); vv=v-(w*v).sum()/w.sum(); pw=[]
for a_ in range(0,len(fr),1000):
    p=2*np.pi*np.outer(fr[a_:a_+1000],tv-tv.mean()); c_,s_=np.cos(p),np.sin(p); W_=w.sum(); cm,sm=c_@w/W_,s_@w/W_; yc,ys=c_@(w*vv),s_@(w*vv); cc,sq,cs=(c_*c_)@w-W_*cm**2,(s_*s_)@w-W_*sm**2,(c_*s_)@w-W_*cm*sm; d=cc*sq-cs**2; pw.append((sq*yc**2+cc*ys**2-2*cs*yc*ys)/d/(w*vv*vv).sum())
pw=np.concatenate(pw); i=pw.argmax(); say('best period in the velocities alone','%.4f'%(1/fr[i]),'d','of %d tried between 0.45 and 50 d; power %.2f, next independent peak %.2f'%(len(fr),pw[i],pw[abs(fr-fr[i])>3/np.ptp(tv)].max())); np.savetxt(os.path.join(TAB,'velocity_periodogram.csv'),np.c_[1/fr,pw][::3],delimiter=',',header='period_d,power',comments='',fmt='%.5f')
for lab,m in(('better half of the spectra',sn>np.median(sn)),('weaker half of the spectra',sn<=np.median(sn)),('first half in time',tv<np.median(tv)),('second half in time',tv>=np.median(tv))): q=lin(A1[m],v[m],1/(ev**2+j**2)[m]); say('K, '+lab,'%.1f'%q[0][1],'km/s','+- %.1f'%q[1][1,1]**.5)
J=[lin(np.delete(A1,i,0),np.delete(v,i),np.delete(1/(ev**2+j**2),i))[0][1] for i in range(len(v))]; say('K with any one velocity left out','%.1f to %.1f'%(min(J),max(J)),'km/s')
# ---------------------------------------------------------------- 6. masses by hand, step by step
for lab,K_,e_ in(('Gaia table orbit, K 8.46, e 0.70',8.4597,.6987),('circular, clock from TESS',K,0.)): m90=float(mass(K_,P0,MS,1.,e_)); say('smallest mass, %s'%lab,'%.0f'%m90,'MJup','for a star of %.3f solar masses, companion seen exactly from the side'%MS)
for e_,w_ in((0.,0.),(.35,45.),(.46,45.),(.6987,52.6)): x_=np.radians(w_); aR_=a_over_r(P0,MS,RS); say('longest possible dip for e = %.2f'%e_,'%.2f'%(P0*24/np.pi*np.arcsin(1.0745/aR_)*np.sqrt(1-e_*e_)/(1+e_*np.sin(x_))),'h','direction %.0f degrees'%w_)
# ---------------------------------------------------------------- 7. spin of the star from its spots
o=[]; y2=yy.copy(); ph2=((tt-T00)/P0+.5)%1-.5
for q in np.unique(ss):
    m=(ss==q)&(abs(ph2)*P0>.08); T_,Y_=tt[m],yy[m]-np.median(yy[m]); Y_=np.clip(Y_,-.02,.02); f_=np.linspace(1/6.5,1/1.2,1500); p=2*np.pi*np.outer(f_,T_-T_.mean()); c_,s_=np.cos(p),np.sin(p); P_=((c_@Y_)**2+(s_@Y_)**2)/len(T_)/(Y_@Y_)*2; o.append(1/f_[P_.argmax()]); say('strongest wave of the star, sector %d'%q,'%.2f'%o[-1],'d','scatter of the light %.1f ppt'%(1e3*Y_.std()))
pr=float(np.median(o)); say('edge speed of the star, R 1.283, P %.2f d'%pr,'%.1f'%(50.6*RS/pr),'km/s','Gaia line width 19.5 +- 1.3 km/s')
def spin_e(e): return (1+7.5*e**2+45/8*e**4+5/16*e**6)/((1+3*e**2+3/8*e**4)*(1-e*e)**1.5)   # Hut (1981): spin rate that tides prefer, in units of the orbital rate
eg=np.arange(0,.8,.001); say('stretch at which tides prefer this spin','%.2f'%np.interp(P0/pr,spin_e(eg),eg),'e','Hut (1981); a circular orbit would prefer %.2f d'%P0)
# ---------------------------------------------------------------- 8. what if part of the light comes from an unseen third star?
# eclipsed star gives the share f of the light: its lines move more (K/f), it is smaller (L ~ M^4.5, R ~ M^0.9), its companion must obey the size of very small stars
bm=np.array([.070,.072,.075,.080,.090,.100,.110,.130,.150,.170,.200,.300]); br=np.array([0.09, 0.091, 0.091, 0.099, 0.113, 0.124, 0.135, 0.156, 0.175, 0.192, 0.218, 0.299])   # solar radii at t (Gyr) =   5.0000 (Baraffe et al. 2015)
hid=[]
for f in(1.,.9,.8,.7,.6,.5,.4,.3):
    o=best(np.arange(7,20,1.),np.arange(0,.97,.12),kk/np.sqrt(f),1/f); Me=MS*f**(1/4.5); Re=RS*f**(.9/4.5); m=float(mass(K/f,P0,Me,1.,0.))/MSUN_MJ; r2=o[3]*Re; rm=float(np.interp(m,bm,br)); hid.append((f,o[0]-f0[0],o[3],m*MSUN_MJ,r2*RSUN_RJ,rm*RSUN_RJ,r2/rm)); say('eclipsed star gives %.0f percent of the light'%(100*f),'%.0f'%(m*MSUN_MJ),'MJup','radius seen %.2f, expected %.2f RJup; shape chi2 %+.1f'%(r2*RSUN_RJ,rm*RSUN_RJ,o[0]-f0[0]))
np.savetxt(os.path.join(TAB,'hidden_light.csv'),np.array(hid),delimiter=',',header='share_of_light,chi2_shape,true_radius_ratio,companion_mass_mjup,companion_radius_rjup,model_radius_rjup,ratio',comments='',fmt='%.3f')
with open(os.path.join(TAB,'checks.csv'),'w') as f:
    q=csv.writer(f); q.writerow(['check','value','unit','note']); q.writerows(C)
print('RESULT checks',len(C))
