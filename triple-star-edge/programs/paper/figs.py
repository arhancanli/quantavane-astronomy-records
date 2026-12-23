"""Figures of the paper. args: folder of the second program, work folder, figure folder"""
import sys,json,glob; W,FG=sys.argv[2],sys.argv[3]; sys.argv=sys.argv[:2]; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
import matplotlib; matplotlib.use('pdf'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':8.5,'font.family':'serif','mathtext.fontset':'stix','axes.linewidth':.6,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False,'legend.fontsize':7.2,'pdf.fonttype':42})
BL,RD,GY,OR,GN='#1f5a99','#b5302a','#8a8f96','#d98514','#2f7d4f'
T=sample(); s8=pick(T,a_sig=8,strict=1)&(T['eo']<.9); a8=pick(T,a_sig=8)&(T['eo']<.9); ST='5631957531114701056'; FA=['6433585551688015360','3237675505981334272']; st=T['id']==ST; fa=np.isin(T['id'],FA)
# 1 edge
f,(a,b)=plt.subplots(1,2,figsize=(7.1,2.9),gridspec_kw=dict(width_ratios=(1.15,1))); m=a8&~s8; a.plot(T['eo'][m],T['R'][m],'o',ms=2.6,mfc='none',mec=GY,mew=.6,label='without the strict flag'); a.plot(T['eo'][s8&~fa&~st],T['R'][s8&~fa&~st],'o',ms=2.6,color=BL,mec='none',label='strict sample')
a.plot(T['eo'][fa],T['R'][fa],'x',ms=6,color=RD,mew=1.4,label='inner orbit false'); a.plot(T['eo'][st],T['R'][st],'*',ms=10,color=OR,mec='k',mew=.4,label='turns backwards')
e=np.linspace(0,.8,200); a.plot(e,MA01(e,0,.35),'k-',lw=1.2,label='Mardling & Aarseth 2001'); a.plot(e,V22(e,.15,.35),'k--',lw=.9,label='Vynatheya et al. 2022'); a.fill_between(e,1,.94*MA01(e,0,.35),color=RD,alpha=.07,lw=0); a.set_yscale('log'); a.set_xlim(0,.8); a.set_ylim(1.8,400); a.set_xlabel('eccentricity of the outer orbit'); a.set_ylabel(r'period ratio $P_{\rm out}/P_{\rm in}$'); a.legend(loc='upper left',ncol=2,fontsize=6.4,columnspacing=.8,handletextpad=.3); a.set_yticks([2,5,10,20,50,100,200,500,1000]); a.set_yticklabels(['2','5','10','20','50','100','200','500','1000']); a.set_ylim(1.8,9000)
h=np.load(W+'/hist.npz'); B=np.arange(-.6,1.0001,.05); b.hist(h['x_seen'],B,color=BL,alpha=.75,label='seen (strict sample)'); n1=np.histogram(h['x_rand'],B)[0]/h['nrep']; n2=np.histogram(h['x_rand'],B,weights=h['w_rand'])[0]/h['nrep']; b.stairs(n1,B,color='k',lw=1.1,label='random pairs'); b.stairs(n2,B,color=RD,lw=1.1,ls='--',label='random pairs, losses of the\nsearch taken into account'); b.axvspan(np.log10(.88),np.log10(1.0),color=OR,alpha=.25,lw=0); b.axvline(0,color='k',lw=.6,ls=':'); b.set_xlabel(r'$\log_{10}$ (period ratio / limit of 2001)'); b.set_ylabel('triples per 0.05'); b.set_xlim(-.6,1); b.set_ylim(0,42); b.legend(loc='upper left')
f.tight_layout(w_pad=1.2); f.savefig(FG+'/fig_edge.pdf'); plt.close()
# 2 injection
F=json.load(open(W+'/facts1.json')); f,(a,b)=plt.subplots(1,2,figsize=(7.1,2.5),sharey=True)
for ax,k in((a,'sim_x'),(b,'sim_R')):
    q=np.array(F[k]); c=(q[:,0]+q[:,1])/2 if k=='sim_x' else np.sqrt(q[:,0]*q[:,1]); ax.errorbar(c,q[:,3],yerr=q[:,4],xerr=[c-q[:,0],q[:,1]-c],fmt='o',ms=4,color=BL,lw=1); ax.set_ylim(0,1)
a.axvspan(np.log10(.88),np.log10(1.0),color=OR,alpha=.25,lw=0); a.set_xlabel(r'$\log_{10}$ (period ratio / limit of 2001) of the invented triple'); a.set_ylabel('share found'); b.set_xscale('log'); b.set_xlabel(r'period ratio $P_{\rm out}/P_{\rm in}$ of the invented triple'); b.set_xticks([2,3,5,10,20,40]); b.set_xticklabels(['2','3','5','10','20','40']); b.minorticks_off()
for e0,l in((0,'0'),(.3,'0.3'),(.5,'0.5')): v=.94*float(MA01(e0,0,.35)); b.axvline(v,color=OR,lw=1); b.text(v*1.03,.05,r'edge at $e_{\rm out}=%s$'%l,rotation=90,fontsize=6.5,va='bottom')
f.tight_layout(w_pad=.8); f.savefig(FG+'/fig_test.pdf'); plt.close()
# 3 gravity
g=np.load(W+'/grid.npz'); GJ=json.load(open(W+'/grid.json')); f,(a,b)=plt.subplots(1,2,figsize=(7.1,2.7)); B=np.linspace(-.16,.02,10)
for h_,c,l in((100,GN,'100 outer orbits'),(1000,BL,'1,000'),(10000,RD,'10,000')):
    y=~((g['fate']>0)&(g['t']<h_)); 
    if h_==100: y&=~((g['t10']>=0)&(g['t10']<100))
    X=[];Y=[];E=[]
    for u,v in zip(B[:-1],B[1:]):
        m=(g['x']>=u)&(g['x']<v); k=y[m].mean(); X.append((u+v)/2); Y.append(k); E.append(max((k*(1-k)/m.sum())**.5,.5/m.sum()))
    a.errorbar(X,Y,yerr=E,fmt='o',ms=3,color=c,lw=.8); p=GJ['%d_MA01'%h_]; z=np.linspace(-.25,.08,200); a.plot(z,1/(1+np.exp(-(z-p[0])/p[2])),color=c,lw=1,label=l)
a.axhline(.5,color='k',lw=.5,ls=':'); a.set_xlim(-.18,.04); a.set_ylim(0,1); a.set_xlabel(r'$\log_{10}$ (period ratio / limit of 2001)'); a.set_ylabel('share of flat triples that survive'); a.legend(loc='upper left')
def rd(fn): 
    try: return {l.split(';')[0]:[float(v) for v in l.split(';')[1:6]] for l in open(fn)}
    except FileNotFoundError: return {}
BO={}; [BO.update(rd(fn)) for fn in sorted(glob.glob(W+'/boot_?.txt'))]; bins=((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.9))
for pre,c,l,d,mk in(('e_out ',BL,'stars, strict sample',-.012,'o'),('all, e_out ',GY,'stars, without the flag',.0,'s')):
    P=[((u+v)/2 if v<.9 else .6,BO.get('%s%.1f to %.1f'%(pre,u,v))) for u,v in bins]; P=[p for p in P if p[1]]
    if P: b.errorbar([p[0]+d for p in P],[p[1][1] for p in P],yerr=[p[1][2] for p in P],fmt=mk,ms=4,color=c,lw=1,label=l)
q=np.array(GJ['bins_10000']); b.errorbar((q[:,0]+q[:,1])/2+.012,q[:,3],yerr=q[:,4],fmt='D',ms=3.5,color=RD,lw=1,label='half of the flat triples broken\nafter 10,000 outer orbits'); b.axhline(0,color='k',lw=.6,ls=':'); b.set_xlabel('eccentricity of the outer orbit'); b.set_ylabel(r'edge: $\log_{10}$ (ratio / limit of 2001)'); b.set_ylim(-.15,.27); b.set_xlim(0,.7); b.legend(loc='upper left')
f.tight_layout(w_pad=1.2); f.savefig(FG+'/fig_gravity.pdf'); plt.close(); print('bins',{k:v for k,v in BO.items()})
# 4 star
try:
    N=json.load(open(W+'/nbody_fit.json')); N['turned']
except Exception as x: print('no fit yet',x); sys.exit()
sys.argv=[sys.argv[0],sys.argv[1],'x']; 
import datetime as dt
f,(a,b)=plt.subplots(1,2,figsize=(7.1,2.8))
for k,c,l in(('listed',BL,'tilt 172$^\\circ$'),('turned',RD,'tilt 116$^\\circ$')):
    z=np.load(W+'/nbody_curve_%s.npz'%k); d=[dt.date(2027,1,1)+dt.timedelta(float(q)-2461406.5) for q in z['jd']]; a.fill_between(d,z['lo'],z['hi'],color=c,alpha=.25,lw=0); a.plot(d,z['med'],color=c,lw=1.3,label=l)
a.axvspan(dt.date(2027,2,15),dt.date(2027,5,1),color=OR,alpha=.12,lw=0); a.set_ylabel(r'velocity (km s$^{-1}$)'); a.set_xlabel('2027'); import matplotlib.dates as md; a.xaxis.set_major_locator(md.MonthLocator()); a.xaxis.set_major_formatter(md.DateFormatter('%b')); a.legend(loc='lower left',ncol=2); a.set_ylim(-7.5,2.5)
z=np.load(W+'/rv_phase.npz'); ph=z['ph']; r=z['r']; s=z['s']; b.errorbar(np.r_[ph,ph+1],np.r_[r,r],yerr=np.r_[s,s],fmt='o',ms=2,color='#c3c7cc',lw=.5,zorder=1); B=np.linspace(0,1,9); X=[];Y=[];E=[]
for u,v in zip(B[:-1],B[1:]): m=(ph>=u)&(ph<v); w_=1/s[m]**2; X.append((u+v)/2); Y.append((w_*r[m]).sum()/w_.sum()); E.append(w_.sum()**-.5)
X,Y,E=map(np.array,(X,Y,E)); b.errorbar(np.r_[X,X+1],np.r_[Y,Y],yerr=np.r_[E,E],fmt='o',ms=4,color='k',lw=1.2,zorder=3,label='mean of the visits'); b.plot(np.r_[z['gp'],z['gp']+1],np.r_[z['g172'],z['g172']],color=BL,lw=1.3,label='tilt 172$^\\circ$'); b.plot(np.r_[z['gp'],z['gp']+1],-np.r_[z['g172'],z['g172']],color=RD,lw=1.3,label='tilt 116$^\\circ$'); b.set_ylim(-9,9); b.set_xlim(0,2); b.set_xlabel('phase of the inner orbit (149.05 d)'); b.set_ylabel(r'velocity, outer orbit off (km s$^{-1}$)'); b.legend(loc='upper right',ncol=3,columnspacing=.8)
f.tight_layout(w_pad=1.2); f.savefig(FG+'/fig_star.pdf'); plt.close(); print('ok 4')
