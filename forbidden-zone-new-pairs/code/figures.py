"""Figures 1 and 2 from data/*.csv, data/*.npz and data/results.json. usage: python figures.py"""
import os,csv,json,numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; R=json.load(open(P+'data/results.json')); plt.rcParams.update({'font.size':8,'font.family':'serif','mathtext.fontset':'stix','axes.linewidth':.6})
B,O,G='#1f5a94','#c4571a','0.55'
def fig1():
    T=[r for r in csv.DictReader(open(P+'data/pairs.csv')) if r['heavy']=='1']; f=lambda k:np.array([float(r[k]) for r in T]); e=np.load(P+'data/edge.npz'); fig,ax=plt.subplots(1,2,figsize=(7.2,2.95),gridspec_kw=dict(width_ratios=[1.25,1]))
    a=ax[0]; a.axhspan(44,113,color=O,alpha=.13,lw=0); a.text(131,76,'claimed\nforbidden\nzone',color=O,ha='right',va='center'); x=np.array([30,140]); a.plot(x,x,color='k',lw=.7); a.fill_between(x,x,140,color='0.93',lw=0)
    p=f('chance_lighter_in_zone_if_no_zone'); m=p>.5; X,Y=f('heavier'),f('lighter')
    for s,c,l in((~m,B,'lighter hole more likely outside'),(m,O,'more likely inside, if there is no zone')): a.errorbar(X[s],Y[s],yerr=[Y[s]-f('lighter_05')[s],f('lighter_95')[s]-Y[s]],fmt='o',ms=3,color=c,elinewidth=.5,alpha=.9,label=l)
    a.set(xlim=(42,133),ylim=(0,100),xlabel='heavier hole [suns]',ylabel='lighter hole [suns]'); a.legend(loc='lower right',fontsize=6.5,frameon=False); a.set_title('(a) the 42 new heavy pairs',fontsize=8.5,loc='left')
    a=ax[1]; q=R['edge_second']['44']; q8=R['edge_second']['28']; a.axvspan(40,49,color=O,alpha=.2,lw=0); a.axvline(44,color=O,lw=1); a.plot(e['E'],e['edge44']/e['edge44'].max(),color=B,lw=1.6,label='42 pairs with a heavier hole of 44 or more:\n%.0f (%.0f to %.0f)'%tuple(q)); a.plot(e['E'],e['edge28']/e['edge28'].max(),color=B,lw=1,ls='--',label='107 pairs with 28 or more:\n%.0f (%.0f to %.0f)'%tuple(q8)); a.text(39.4,1.03,'claim',color=O,ha='right'); a.set(xlim=(30,85),ylim=(0,1.12),xlabel='edge of the lighter hole, new pairs alone [suns]',ylabel='likelihood (largest = 1)',yticks=[0,.5,1]); a.text(57,1.05,'solid: 42 pairs with a\nheavier hole of 44\nsuns or more:\n%.0f suns (%.0f to %.0f)'%tuple(q),fontsize=7,va='top',color=B); a.text(57,.62,'dashed: 107 pairs\nwith 28 or more:\n%.0f suns (%.0f to %.0f)'%tuple(q8),fontsize=7,va='top',color=B); a.set_title('(b) where the lighter holes end',fontsize=8.5,loc='left')
    fig.tight_layout(w_pad=1.2); fig.savefig(P+'tex/fig_edge.pdf'); return fig
def fig2():
    import sys; sys.path.insert(0,P+'code'); from collect import table; T=table(R)[1:]; lab=['one power law up to\nthe heavier mass','LVK default model','smooth fall,\nour fit (program 2)','steep fall,\nour fit (program 1)','one mass law, free power\nof the mass ratio','smooth fit released by the\nauthors of the claim']
    fig,a=plt.subplots(figsize=(4.9,3.1))
    for i in range(6):
        y=5-i; c,j=T[i][2],T[i][5]
        for v,dy,col,h in((c,.2,B,.36),(j,-.2,'#9db8d2',.3)):
            if v=='': continue
            a.barh(y+dy,v,height=h,color=col); s=('%+.1f'%v).replace('-','\u2212'); s=s[1:] if s in('+0.0','\u22120.0') else s; hi=T[i][4] if (dy>0 and T[i][4]!='') else v
            a.text((max(v,0) if v>=-.05 else v)+(.25 if v>=-.05 else -.25),y+dy,s,va='center',ha='left' if v>=-.05 else 'right',fontsize=7.5)
    a.axvline(0,color='k',lw=.7); [a.axvline(v,color='k',lw=.6,ls=':') for v in(-3,3)]; a.set_yticks(range(5,-1,-1),lab,fontsize=7); a.set(xlim=(-7.5,8.5),ylim=(-1.75,6.05),xlabel=r'ln odds for the zone (dotted: 20 to 1)'); a.text(8.3,5.72,'zone',ha='right',fontsize=7,style='italic'); a.text(-7.3,5.72,'no zone',fontsize=7,style='italic')
    a.barh([-9],[1],color=B,label='42 pairs, given the heavier masses'); a.barh([-9],[1],color='#9db8d2',label='all 107 pairs above 28 suns'); a.legend(fontsize=6.3,frameon=False,loc='lower right',bbox_to_anchor=(1.02,-.03))
    fig.tight_layout(w_pad=1.); fig.savefig(P+'tex/fig_odds.pdf'); return fig
if __name__=='__main__':
    fig1().savefig(os.environ.get('FZ_PNG','/tmp')+'/fz1.png',dpi=130) if 'FZ_PNG' in os.environ else fig1(); fig2().savefig(os.environ['FZ_PNG']+'/fz2.png',dpi=130) if 'FZ_PNG' in os.environ else fig2(); print('figures written')
