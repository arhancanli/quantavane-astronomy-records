import json,sys
from direction import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as P
P.rcParams.update({'font.size':9,'font.family':'serif','mathtext.fontset':'stix','axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True})
F=os.path.join(H,'..','paper','');os.makedirs(F,exist_ok=True);R=json.load(open(os.path.join(O,'result.json')));T,To,T2=template('main'),template('old'),template('two_q1');B,G,Rd,Gr='#1f4e9c','#2b8a57','#b5382a','0.55'
# 1 template functions
f,a=P.subplots(1,2,figsize=(7,2.75));u=np.geomspace(.6,12,200);E8=np.array([.12,.3,.5,.8,1.3,2.,3.2,6.,14.]);U8=np.sqrt(E8[1:]*E8[:-1]);r=np.array(tables('main','r'));m,e=r.mean(0),r.std(0,ddof=1)/len(r)**.5
z=json.load(open(os.path.join(O,'second_template.json')))
for i,(x,nm) in enumerate(((a[0],'d'),(a[1],'e'))):
    x.plot(u,getattr(To,nm)(u),c=Gr,ls='--',lw=1.3,label='first simulation');x.plot(u,getattr(T,nm)(u),c=Rd,lw=1.6,label='repaired');x.plot(u,getattr(T2,nm)(u),c=B,lw=1,ls=':',label='two-body force')
    x.errorbar(U8*.97,m[:,i],e[:,i],fmt='o',ms=3.5,c=Rd,lw=.9);x.errorbar(U8*1.03,z[nm],z[nm+'_err'],fmt='s',ms=3.5,mfc='w',c='k',lw=.9,label='second program');x.set_xscale('log');x.axhline(0,c='k',lw=.5);x.set_xlabel('separation $u=s/r_{\\rm M}$');x.set_xticks([.2,.5,1,2,5,10]);x.set_xticklabels(['0.2','0.5','1','2','5','10']);x.set_xlim(.15,14)
a[0].set_ylabel('$d(u)$, speed channel');a[1].set_ylabel('$e(u)$, velocity direction');a[0].legend(frameon=False,fontsize=7.5,loc='upper left');P.tight_layout(pad=.5);P.savefig(F+'fig_template.pdf');P.close()
# 2 the data: amplitude in bins of the angle between pair and field
W=sub(read('wide'),read('wide')['u']>.6);Z=prep(W,T);T1,Tz=TQ(Z,axis(W,'true')),TQ(Z,axis(W,'pole'));c=R['cal'];sb=T1[0];ph=np.degrees(np.abs((Z['ph']+np.pi/2)%np.pi-np.pi/2));ed=np.linspace(0,90,10);xc_=.5*(ed[1:]+ed[:-1]);A,_=both(W,T);A[:6]=R['raw'][0]          # the numbers of the full sample (u>0.5) for lines and labels
amp=Z['d']*.5*sb;q=np.digitize(ph,ed)-1;cz=.5*Z['d']*(Tz[0]*np.cos(2*Z['ph'])+Tz[1]*np.sin(2*Z['ph']));f,a=P.subplots(1,2,figsize=(7,2.9))
D=np.array([[(amp*Z['y'])[q==j].sum(),(amp**2*Z['I'])[q==j].sum(),((amp*Z['y'])[q==j]**2).sum()**.5,(amp*Z['I']*(A[2]*amp*np.cos(2*Z['ph'])+A[4]*cz))[q==j].sum()] for j in range(9)])
a[0].errorbar(xc_,D[:,0]/D[:,1]/c[0],D[:,2]/D[:,1]/c[0],fmt='ko',ms=4,lw=1);t=np.linspace(0,90,100);a[0].plot(t,np.cos(2*np.radians(t)),c=Rd,lw=1.5,label='QUMOND');a[0].plot(t,0*t,c=B,lw=1.2,label='Newton');a[0].plot(t,A[0]/c[0]*np.cos(2*np.radians(t)),c=Gr,ls='--',lw=1.2,label=f'fit, $A={A[0]/c[0]:+.2f}$');a[0].plot(xc_,D[:,3]/D[:,1]/c[0],c=G,ls=':',lw=1.4,label=f'fit with pole term, $A={A[2]/c[2]:+.2f}$')
a[0].set_xlabel('angle between pair and field on the sky (deg)');a[0].set_ylabel('speed difference / QUMOND size');a[0].legend(frameon=False,fontsize=7.5);a[0].set_xlim(0,90);a[0].set_ylim(-3.6,2.3)
Y=Z['e']*sb*(np.cos(2*(Z['ph']+Z['psi']))-Z['c']*np.cos(2*Z['ph']));V=(Z['e']*sb)**2;D=np.array([[Y[q==j].sum(),V[q==j].sum(),(Y[q==j]**2).sum()**.5] for j in range(9)]);a[1].errorbar(xc_,D[:,0]/D[:,1]/c[1],D[:,2]/D[:,1]/c[1],fmt='ko',ms=4,lw=1);a[1].axhline(1,c=Rd,lw=1.5);a[1].axhline(0,c=B,lw=1.2);a[1].axhline(A[1]/c[1],c=Gr,ls='--',lw=1.2,label=f'mean, $A={A[1]/c[1]:+.2f}$');a[1].legend(frameon=False,fontsize=7.5)
a[1].set_xlim(0,90);a[1].set_xlabel('angle between pair and field on the sky (deg)');a[1].set_ylabel('velocity direction / QUMOND size');P.tight_layout(pad=.5);P.savefig(F+'fig_data.pdf');P.close()
json.dump(dict(sel=int(len(W['u'])),bins=D.tolist()),open(os.path.join(O,'fig2.json'),'w'))
# 3 summary
S=json.load(open(os.path.join(O,'second.json')));R1=json.load(open(os.path.join(O,'result_v1.json')))['main'];L=[('speed, no pole term',R['main']['nopole_speed'],'k'),('velocity direction, no pole term',R['main']['nopole_direction'],'k'),('both, no pole term',R['main']['nopole_both'],Rd),('both, pole term free',R['main']['pole_both'],Rd),None,
 ('version 1, no pole term',R1['nopole_both'],'0.35'),('version 1, pole term free',R1['pole_both'],'0.35'),None,('before the repair, no pole term',R['old']['nopole_both'],Gr),('before the repair, pole term free',R['old']['pole_both'],Gr),None,('second program, no pole term',S['nopole_both'],B),('second program, pole term free',S['pole_both'],B),None,('new close pairs, no pole term',R['control']['nopole_both'],G),('new close pairs, pole term free',R['control']['pole_both'],G)]
f,x=P.subplots(figsize=(5.6,3.5));y=0;tk=[];tl=[]
for q in L:
    if q is None: y-=.5;continue
    x.errorbar(q[1][0],y,xerr=q[1][1],fmt='o',ms=4,c=q[2],lw=1.2);tk.append(y);tl.append(q[0]);y-=1
x.axvline(0,c=B,lw=1);x.axvline(1,c=Rd,lw=1);x.set_yticks(tk);x.set_yticklabels(tl,fontsize=8);x.set_xlabel('$A$   (0 = Newton, 1 = QUMOND)');x.set_ylim(y+.3,.7);P.tight_layout(pad=.5);P.savefig(F+'fig_summary.pdf')
