"""Figures 1 to 4 from the tables."""
import csv,gzip,os,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from math import log,exp
H=os.path.dirname(os.path.abspath(__file__)); T=os.path.join(H,'..','tables','') if os.path.isdir(os.path.join(H,'..','tables')) else os.path.join(H,'..','files','tables',''); O=sys.argv[1] if len(sys.argv)>1 else H
plt.rcParams.update({'font.family':'serif','font.size':8,'mathtext.fontset':'stix','axes.linewidth':.6,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False,'legend.fontsize':7,'pdf.fonttype':42})
def rd(n): f=gzip.open(T+n,'rt') if n.endswith('.gz') else open(T+n); return list(csv.DictReader(f))
CA,CB,CR='#1b4f8a','#c8631c','#222222'; PL=['K2-18b','TOI-270d','TOI-732c']; NM={'K2-18b':'K2-18 b','TOI-270d':'TOI-270 d','TOI-732c':'TOI-732 c'}
S=rd('spectra.csv'); FA=rd('fakes_program_A.csv.gz'); FB=rd('fakes_program_B.csv.gz')
# 1 spectra and chance curves
fig,ax=plt.subplots(2,3,figsize=(7.1,4.3))
for k,p in enumerate(PL):
    a=ax[0,k]
    for s,c,dx,m in (('JExoRES',CA,-.025,'o'),('JexoPipe',CB,.025,'s')):
        d=np.array([[float(x[q]) for q in('wavelength_um','depth_ppm','error_ppm')] for x in S if x['planet']==p and x['reduction']==s and x['used']=='1']); w=1/d[:,2]**2; y=d[:,1]-(d[:,1]*w).sum()/w.sum(); a.errorbar(d[:,0]+dx,y,d[:,2],fmt=m,ms=2.4,lw=.6,color=c,label=s)
    a.axhline(0,c='.5',lw=.6); a.set_title(NM[p],fontsize=9); a.set_xlabel('wavelength (µm)',labelpad=1); a.set_xlim(5.3,12.1); a.set_ylim(-760,900) if p!='TOI-270d' else a.set_ylim(-520,560)
    if k==0: a.legend(loc='upper left',ncol=2,handletextpad=.1,columnspacing=.8); a.set_ylabel('depth minus its mean (ppm)')
    a=ax[1,k]; t=np.linspace(-.3,5.2,150)
    MA=np.sort([float(x['best_lnB']) for x in FA if x['planet']==p and x['case']=='quoted']); MB=np.sort([float(x['best_lnB']) for x in FB if x['planet']==p and x['case']=='quoted' and x['baseline']=='gas'])
    ra=max(min(float(x['lnB_JExoRES']),float(x['lnB_JexoPipe'])) for x in rd('real_lnB.csv') if x['program']=='A' and x['planet']==p); rb=[float(x['best_lnB']) for x in FB if x['planet']==p and x['case']=='real' and x['baseline']=='gas'][0]
    for M,r,c,l,mk in((MA,ra,CA,'program A','o'),(MB,rb,CB,'program B','s')):
        f=np.array([(M>=x).mean() for x in t]); f[f<2e-4]=np.nan; a.semilogy(t,f,c=c,lw=1,label=l); pr=((M>=r).sum()+1)/(len(M)+1); a.plot([r,r],[2e-4,pr],c=c,lw=.7,ls=':'); a.plot(r,pr,mk,c=c,ms=5,mec='k',mew=.5)
    a.set_ylim(2e-4,1.2); a.set_xlim(-.3,5.2); a.set_xlabel('ln B of the best of all molecules',labelpad=1)
    if k==0: a.legend(loc='upper right'); a.set_ylabel('chance that noise does this or better')
plt.tight_layout(w_pad=.4,h_pad=.6); plt.savefig(O+'/fig1.pdf'); plt.close()
# 2 ladder
fig,a=plt.subplots(figsize=(3.45,2.75)); L=rd('library_size.csv'); D=rd('dms_alone.csv')
for t,c,m,l in(('A',CA,'o','program A'),('B',CB,'s','program B')):
    x=[int(q['molecules']) for q in L if q['program']==t]; y=[float(q['chance']) for q in L if q['program']==t]; d=[(int(q['hits'])+1)/(int(q['fakes'])+1) for q in D if q['program']==t and q['case']=='quoted'][0]; a.loglog([1]+x[1:],[d]+y[1:],'-'+m,c=c,ms=3,lw=.9,label=l)
    s=log(y[-1]/y[-3])/log(x[-1]/x[-3]); u=np.array([x[-1],661]); a.plot(u,y[-1]*(u/x[-1])**s,'--',c=c,lw=.8)
a.set_xlabel('number of molecules looked at'); a.set_ylabel('chance that one of them does as well\nin noise as DMS did in K2-18 b'); a.set_xlim(.8,1100); a.set_ylim(2e-4,.2)
for x,t in((1,'DMS\nalone'),(16,'2025 paper'),(156,'this\nwork'),(661,'2026\nsearch')): a.axvline(x,c='.75',lw=.5,zorder=0); a.text(x*(1.1 if x<600 else .92),2.4e-4 if x>1 else 1.1e-3,t.replace('\n',' '),fontsize=6.6,color='.35',va='bottom',ha='left' if x<600 else 'right',rotation=90)
a.legend(loc='upper left'); plt.tight_layout(); plt.savefig(O+'/fig2.pdf'); plt.close()
# 3 joint chance under different assumptions
def pm(rows,p,case,base=None):
    q=[float(x['best_lnB']) for x in rows if x['planet']==p and x['case']==case and (base is None or x['baseline']==base)]
    return np.array(q)
RA={p:max(min(float(x['lnB_JExoRES']),float(x['lnB_JexoPipe'])) for x in rd('real_lnB.csv') if x['program']=='A' and x['planet']==p) for p in PL}; RB={p:float([x for x in FB if x['planet']==p and x['case']=='real' and x['baseline']=='gas'][0]['best_lnB']) for p in PL}
def P(t,case,ps=PL):
    o=[]
    for p in ps: q=pm(FA,p,case) if t=='A' else pm(FB,p,case,'gas'); r=RA[p] if t=='A' else RB[p]; o.append(((q>=r).sum()+1)/(len(q)+1))
    return o
def fi(o): h=-sum(log(x) for x in o); n=len(o); s=u=1.; 
def fisher(o):
    h=-sum(log(x) for x in o); s=t=1.
    for i in range(1,len(o)): t*=h/i; s+=t
    return exp(-h)*s
rng=np.random.default_rng(3); u=np.log(np.sort(rng.random((400000,10)),1)[:,:3]).sum(1); best3=lambda o:(u<=sum(log(x) for x in o)).mean()
R=[('errors as quoted: the three as one class',fisher(P('A','quoted')),fisher(P('B','quoted'))),('  without K2-18 b, the first hint',fisher(P('A','quoted',PL[1:])),fisher(P('B','quoted',PL[1:]))),('  counted as the best three of ten',best3(P('A','quoted')),best3(P('B','quoted'))),
   ('neighbours correlated by 0.15',fisher(P('A','corr0.15')),fisher(P('B','corr0.15'))),('neighbours correlated by 0.3',fisher(P('A','corr0.30')),fisher(P('B','corr0.3'))),('errors enlarged until the plain model fits',fisher(P('A','scaled_to_fit')),None),('errors 20 per cent larger',fisher(P('A','x1.2')),fisher(P('B','x1.2'))),('scatter between teams added on top',None,fisher(P('B','team'))),('errors 30 per cent larger',fisher(P('A','x1.3')),fisher(P('B','x1.3')))]
fig,a=plt.subplots(figsize=(7.1,2.5)); a.axvspan(1e-4,.0027,color='#dfeadf',lw=0); a.axvspan(.0027,.05,color='#f3eedd',lw=0); a.axvspan(.05,.3,color='#f3dede',lw=0)
for i,(n,x,y) in enumerate(R):
    j=len(R)-1-i; a.axhline(j,c='.85',lw=.4)
    if x: a.plot(x,j+.13,'o',c=CA,ms=4.5,label='program A' if i==0 else None)
    if y: a.plot(y,j-.13,'s',c=CB,ms=4.2,label='program B' if i==0 else None)
    print(n,'A %.5f'%x if x else 'A -','B %.5f'%y if y else 'B -')
a.set_xscale('log'); a.set_xlim(1e-4,.3); a.set_ylim(-.6,len(R)+.5); a.set_yticks(range(len(R))); a.set_yticklabels([r[0] for r in R][::-1]); a.tick_params(axis='y',length=0); a.set_xlabel('chance that noise gives hints this strong on all three planets together',labelpad=1)
for x,t in((5.2e-4,'noise does not explain it'),(.0116,'undecided'),(.122,'noise explains it')): a.text(x,len(R)+.12,t.replace('\n',' '),ha='center',va='top',fontsize=6.6,color='.3')
a.legend(loc='lower left'); plt.tight_layout(); plt.savefig(O+'/fig3.pdf'); plt.close()
# 4 prediction
if os.path.exists(T+'prediction_three_gases_A.csv.gz'):
    q=rd('prediction_three_gases_A.csv.gz'); g=lambda t,e:np.array([float(x['best3_lnB_both']) for x in q if x['truth']==t and float(x['error_scale'])==e]); fig,a=plt.subplots(figsize=(3.45,2.5)); b=np.arange(-1.5,10.6,.25)
    a.hist(np.clip(g('noise',1),-1.4,10.4),b,density=True,histtype='step',color='.35',lw=1.1,label='noise only'); a.hist(np.clip(g('real',1),-1.4,10.4),b,density=True,histtype='stepfilled',color='#1b4f8a55',lw=0,label='one of the three gases is there'); a.axvline(2,c='k',lw=.8,ls='--'); a.axvline(-.2,c='k',lw=.8,ls=':'); a.set_xlim(-1.5,10.5); a.set_xlabel('second visit alone: best ln B of the three named gases'); a.set_ylabel('share per unit of ln B'); a.legend(); plt.tight_layout(); plt.savefig(O+'/fig4.pdf'); plt.close()
