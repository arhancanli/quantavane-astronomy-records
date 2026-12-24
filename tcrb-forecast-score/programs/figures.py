"""The figure of the paper, from tables/ only.   python programs/figures.py   (matplotlib)"""
import csv,os,sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); NOW=2026.98
plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','Times New Roman','DejaVu Serif'],'mathtext.fontset':'stix','font.size':8.5,'axes.linewidth':.7})
X={int(x['number']):x for x in csv.DictReader(open('tables/forecasts.csv',encoding='utf-8'))}; PAST,OPEN='#b8860b','#1f5fa8'
G=[('Bright state, dip, shifted 1946 curve',[(50,'2016'),(3,'2019*'),(5,'2020'),(6,'2023'),(8,'2023'),(7,'2023*'),(9,'2024'),(54,'2026'),(17,'2026, deposit')]),('Intervals between eruptions',[(1,'1946*'),(2,'2010'),(4,'2020'),(13,'2026'),(16,'2026*')]),('Whole number of orbits',[(10,'2024*')]),('Several studies quoted',[(51,'2024*'),(11,'2025'),(52,'2025*'),(53,'2026')])]
fig,(a,b)=plt.subplots(1,2,figsize=(7.4,3.95),gridspec_kw=dict(width_ratios=[1.35,1],wspace=.16)); y=0; ticks=[]; labs=[]
for name,rows in G:
    a.text(2022.62,y,name,fontsize=8.5,fontweight='bold',va='center'); y-=1
    for n,lab in rows:
        x=X[n]; f=x['form']; assert x['star']=='T CrB'
        if f=='range': lo,hi=float(x['from']),float(x['to']); a.plot([lo,hi],[y,y],lw=5.5,solid_capstyle='butt',color=PAST if hi<NOW else OPEN,alpha=.45 if n in(50,51,11,53) else .9)
        elif f=='error': c,e=float(x['centre']),float(x['error']); col=PAST if c+e<NOW else OPEN; a.errorbar(c,y,xerr=e,fmt='o',ms=4,capsize=2.5,lw=1.2,color=col)
        elif f=='date':
            c=float(x['centre']); a.plot(c,y,'o',ms=4.5,mfc='white',mew=1.2,color=PAST if n!=2 else OPEN)
        elif f=='list of dates':
            for d in (2025.236,2025.857,2026.480,2027.103,2027.726): a.plot(d,y,'|',ms=8,mew=1.8,color=PAST if d<NOW else OPEN)
        elif n==54: a.plot(2026.96,y,'o',ms=4.5,mfc='white',mew=1.2,color=OPEN)
        ticks.append(y); labs.append(lab); y-=1
    y-=.25
a.axvline(NOW,color='k',lw=.9); a.text(NOW+.08,.15,'24 Dec 2026',fontsize=7.5,va='center'); a.set_yticks(ticks); a.set_yticklabels(labs,fontsize=7.8); a.set_xlim(2022.5,2029.3); a.set_ylim(y+.6,.9); a.set_xticks(range(2023,2030)); a.tick_params(axis='y',length=0); a.set_xlabel('date given for the eruption'); a.grid(axis='x',lw=.3,color='.8'); a.set_axisbelow(True)
a.legend(handles=[Line2D([],[],marker='o',ms=4,color=PAST,lw=1.2,label='gone by'),Line2D([],[],marker='o',ms=4,color=OPEN,lw=1.2,label='still open')],loc='lower right',fontsize=7.5,frameon=True,framealpha=1,edgecolor='.8')
a.set_title('Printed dates, by reason and year of print',fontsize=9)
C=[r for r in csv.DictReader(open('tables/chances.csv'))]; T=sorted({float(r['date']) for r in C}); band={}
for r in C: band.setdefault((r['record'],float(r['date'])),[]).append(100*float(r['chance']))
b.axvspan(2027.0645,2027.41,color='.85',lw=0)
for k,c,l,z in (('C','#7a9f35','1217, 1787, 1866, 1946',1),('mix',OPEN,'weighted mean',2),('A','#c0504d','1866 and 1946 only',3)):
    lo=[min(band[k,t]) for t in T]; hi=[max(band[k,t]) for t in T]; b.fill_between([NOW]+T,[0]+lo,[0]+hi,color=c,alpha=.38,lw=0,label=l,zorder=z); b.plot([NOW]+T,[0]+lo,color=c,lw=.8,zorder=z); b.plot([NOW]+T,[0]+hi,color=c,lw=.8,zorder=z)
b.set_xlim(2026.9,2035); b.set_ylim(0,100); b.set_xlabel('date'); b.yaxis.tick_right(); b.yaxis.set_label_position('right'); b.set_ylabel('per cent'); b.legend(fontsize=7.5,loc='upper left',bbox_to_anchor=(.075,.995),frameon=True,framealpha=1,edgecolor='w',title='eruptions used',title_fontsize=7.5).set_zorder(.8); b.grid(lw=.3,color='.8'); b.set_axisbelow(True)
b.set_title('Chance to have erupted, from past eruptions only',fontsize=9)
fig.savefig('figures/tcrb.pdf',bbox_inches='tight',metadata={'Creator':'','Producer':'','CreationDate':None}); fig.savefig('figures/tcrb.png',dpi=200,bbox_inches='tight'); print('RESULT figure',len(ticks),'rows',len(T),'dates')
