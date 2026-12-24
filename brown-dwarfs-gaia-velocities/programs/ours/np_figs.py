import sys; sys.path.insert(0,'code'); sys.path.insert(0,'check2'); import csv,json,collections,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from npc_vel import orbit,vel,sv,F
R=list(csv.DictReader(open('release/tables/main_table.csv'))); f=lambda r,k: float(r[k])
plt.rcParams.update({'font.size':8.5,'font.family':'serif'}); fig=plt.figure(figsize=(12.4,8.2)); g=fig.add_gridspec(3,2,width_ratios=[1.25,1],hspace=.38,wspace=.34); a=fig.add_subplot(g[:,0]); y=len(R)+6; lab=[];pos=[]; last=None; col={'CONFIRMED':'#b2182b','CONTROL, passes':'#b2182b','motion confirmed, mass at the border':'#ef8a62','agrees':'#2166ac','one difference':'#67a9cf'}
for r in R:
    v=r['verdict'] if not r['verdict'].startswith('undecided') else 'undecided'
    if last and v!=last: y-=1
    last=v; c=col.get(v,'.55'); x,s=f(r,'f'),f(r,'sf'); a.errorbar(x,y,xerr=s,fmt='o',color=c,mfc='w' if int(r['epochs'])<=2 else c,ms=4.5,lw=1.2)
    if r['gv'] and r['gsf'] not in('','nan') and f(r,'gsf')<.45: a.errorbar(f(r,'gf'),y-.32,xerr=f(r,'gsf'),fmt='s',color='.25',ms=2.6,lw=.7)
    if r['name']=='BD+29 2346': a.errorbar(1.03,y+.36,xerr=.06,fmt='D',color='k',ms=3.5)
    lab.append(f"{r['name']}  {f(r,'m'):.0f}, {r['epochs']} ep."); pos.append(y); y-=1
a.axvline(1,color='k',lw=.9); a.axvline(0,color='.6',ls='--',lw=.8); a.axvspan(.4,.7,color='#fdb863',alpha=.25,lw=0); a.text(.55,min(pos)-1.4,'two similar\nstars',ha='center',va='top',fontsize=7.5); a.text(0,min(pos)-1.4,'no motion',ha='center',va='top',fontsize=7.5); a.text(1,min(pos)-1.4,'dark companion',ha='center',va='top',fontsize=7.5); a.set_yticks(pos,lab,fontsize=7.6); a.set_xlim(-.2,1.75); a.set_ylim(min(pos)-3.4,max(pos)+1); a.set_xlabel('f = measured motion / motion predicted from the Gaia orbit')
for c,m,l in (('#b2182b','o','confirmed, control'),('#ef8a62','o','motion confirmed, mass at the border'),('#2166ac','o','agrees'),('.55','o','undecided')): a.plot([],[],m,color=c,label=l)
a.plot([],[],'o',mfc='w',color='#67a9cf',label='two epochs or fewer'); a.plot([],[],'s',color='.25',ms=3,label='Gaia epoch velocities'); a.plot([],[],'D',color='k',ms=3.5,label='with SOPHIE and ELODIE'); a.legend(fontsize=7,loc='upper center',bbox_to_anchor=(.42,-.065),ncol=4,frameon=False,columnspacing=1,handletextpad=.3)
rv=json.load(open('check2/vel.json')); el={(q['source_id'],q['solution_type']):q for k in('main','supp') for q in csv.DictReader(open(f'data/el_{k}.csv'))}
def panel(ax,s,phase,title,extra=False):
    o=rv[s]; mu,L,_=orbit(el[(s,o['st'])]); jd,v,sg=(np.array(o[k]) for k in('jd','v','sg')); rng=np.random.default_rng(2); p=mu+rng.normal(size=(1500,7))@L.T; p[0]=mu; p=p[(p[:,3]>0)&(p[:,3]<.97)&(p[:,5]>.5*mu[5])]; w=1/sg**2; m=o['sign']*vel(p,jd); gg=((v-m)@w)/w.sum(); chi=(((v-m-gg[:,None])**2)@w)
    P=mu[5]; T=np.linspace(jd.min()-.06*np.ptp(jd),jd.max()+.06*np.ptp(jd),500) if not phase else 2457936.875+mu[6]+np.linspace(0,1,300)*P
    if extra: T=np.linspace(2452200,2459300,900); W=np.exp(-.5*(chi-chi.min())); idx=rng.choice(len(p),400,p=W/W.sum())
    else: idx=np.arange(min(400,len(p)))
    c=o['sign']*vel(p[idx],T); lo,hi=np.percentile(c,[16,84],axis=0); k=chi.argmin() if extra else 0; mid=o['sign']*vel(p[k],T)[0]; off=(((v-o['sign']*vel(p[k],jd)[0])@w)/w.sum()); X=np.linspace(0,1,300) if phase else T-2450000
    ax.fill_between(X,lo,hi,color='#9ecae1',lw=0,label='predicted from the Gaia orbit'); ax.plot(X,mid,color='#08519c',lw=.8); xv=((jd-2457936.875-mu[6])/P)%1 if phase else jd-2450000; ax.errorbar(xv,v-off,sg,fmt='o',color='#b2182b',ms=3,capsize=1.5,lw=.8,label='APOGEE'); ax.set_title(title,fontsize=9); ax.set_ylabel('velocity, km/s'); ax.set_xlabel('orbital phase' if phase else 'Julian day $-$ 2450000')
    if extra:
        h=[l.split('\t') for l in open('check2/soph.tsv').read().splitlines()[3:]]; t=np.array([float(x[3])-50000+.5 for x in h]); yv=np.array([float(x[4]) for x in h]); e=np.array([x[2].strip()=='E' for x in h]); d=.274-off; ax.plot(t[~e],yv[~e]+d,'kD',ms=3,label='SOPHIE'); ax.plot(t[e],yv[e]+d,'k^',ms=5,label='ELODIE 2002')
    ax.legend(fontsize=6.8,frameon=False,loc=(.36,.52) if extra else 'best')
panel(fig.add_subplot(g[0,1]),'2107203009456314496',False,'KOI-7151: 26 Jupiter masses, 11 epochs'); panel(fig.add_subplot(g[1,1]),'1464103812327049984',False,'BD+29 2346: 67 Jupiter masses, velocities from 2002 to 2019',True); panel(fig.add_subplot(g[2,1]),'1463814468970812032',True,'Control UCAC4 591-051095: 59 Jupiter masses, 65 days')
fig.savefig('release/figures/forest.pdf',bbox_inches='tight'); fig.savefig('release/figures/forest.png',dpi=95,bbox_inches='tight'); print('RESULT figs')
