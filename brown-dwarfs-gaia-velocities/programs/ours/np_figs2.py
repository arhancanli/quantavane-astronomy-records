import sys; sys.path.insert(0,'code'); sys.path.insert(0,'check2'); src=open('code/np_figs.py').read(); import csv,json,collections,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from npc_vel import orbit,vel,sv,F
R=[r for r in csv.DictReader(open('release/tables/main_table.csv')) if r['list']=='brown dwarf list' or r['name']=='KOI-7151']; R.sort(key=lambda r:r['name']!='KOI-7151'); f=lambda r,k: float(r[k])
plt.rcParams.update({'font.size':8.5,'font.family':'serif'}); fig=plt.figure(figsize=(12.4,6.6)); g=fig.add_gridspec(3,2,width_ratios=[1.25,1],hspace=.5,wspace=.32); a=fig.add_subplot(g[:,0]); y=40.; lab=[];pos=[];last=None; col={'confirmed':'#b2182b','control, passes':'#b2182b','motion confirmed, mass at the border':'#ef8a62','agrees':'#2166ac','one difference':'#67a9cf','undecided':'.6','contradicted':'k'}
for r in R:
    k=(r['list'],r['verdict'] in('undecided',),r['verdict']=='contradicted')
    if last and k!=last: y-=.8
    last=k; c=col[r['verdict']]; x,s=f(r,'f'),f(r,'sf'); a.errorbar(x,y,xerr=s,fmt='X' if r['verdict']=='contradicted' else 'o',color=c,mfc='w' if int(r['epochs'])<=2 and r['verdict']!='contradicted' else c,ms=5,lw=1.2)
    if r['gaia_vel']=='WITNESS': a.errorbar(f(r,'gf'),y-.3,xerr=f(r,'gsf'),fmt='s',color='.3',ms=2.8,lw=.7)
    lab.append(f"{r['name']}  {f(r,'m'):.0f}, {r['epochs']} ep."); pos.append(y); y-=1
a.axvline(1,color='k',lw=.9); a.axvline(0,color='.6',ls='--',lw=.8); a.axvspan(.4,.7,color='#fdb863',alpha=.25,lw=0); b=min(pos)-1.
for x,t in ((0,'no motion'),(.55,'two similar\nstars'),(1,'dark\ncompanion')): a.text(x,b,t,ha='center',va='top',fontsize=7.5)
a.set_yticks(pos,lab,fontsize=7.8); a.set_xlim(-.25,3.0); a.set_ylim(b-2.2,max(pos)+.9); a.set_xlabel('f = measured motion / motion predicted from the Gaia orbit')
for c,m,l in (('#b2182b','o','confirmed, control'),('#ef8a62','o','motion confirmed, mass at the border'),('#2166ac','o','agrees'),('.6','o','undecided'),('k','X','contradicted by the rule')): a.plot([],[],m,color=c,label=l)
a.plot([],[],'o',mfc='w',color='#67a9cf',label='two epochs'); a.plot([],[],'s',color='.3',ms=3,label="Gaia's epoch velocities"); a.legend(fontsize=7,loc='upper right',frameon=False)
i=src.index("rv=json.load(open('check2/vel.json'))"); s=src[i:src.index("fig.savefig('release/figures/forest.pdf'")].replace('KOI-7151: 26 Jupiter masses','KOI-7151: 25 Jupiter masses'); exec(s)
fig.savefig('release/figures/forest.pdf',bbox_inches='tight'); fig.savefig('release/figures/forest.png',dpi=95,bbox_inches='tight'); print('RESULT figs2')
