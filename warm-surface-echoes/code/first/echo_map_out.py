"""After opening: figures, table of events, the sums of the artificial catalogues for three headline cases. python echo_map_out.py"""
import os,sys,json,csv,numpy as np
from importlib import util
_p=os.path.join(os.path.dirname(os.path.abspath(__file__)),'echo_map_sum.py'); _s=util.spec_from_file_location('ems',_p); S=util.module_from_spec(_s); _s.loader.exec_module(S); M=S.M; W=M.W; KG=M.KG
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
r=json.load(open(W+'result.json')); L0=np.log10(S.LP); x=KG+L0; plt.rcParams.update({'font.size':9,'font.family':'serif','mathtext.fontset':'stix'})
def fig_map():
    f,ax=plt.subplots(2,1,figsize=(7.2,4.2),sharex=True,sharey=True)
    for a,fam,t,c in ((ax[0],'int+','phase sign +','C0'),(ax[1],'int-','phase sign $-$','C2')):
        o=r[fam]; n=len(KG); a.fill_between(x,o['exp16'][:n],o['exp84'][:n],color='0.82',lw=0,label='what noise alone would give (68%)'); a.plot(x,o['limit'][:n],color=c,lw=2,label='42 mergers'); a.plot(x,o['without GW250114'][:n],color='C1',lw=.9,label='without GW250114')
        a.axhline(1,color='r',lw=1.2); a.text(x[-1],1.06,'full echo, if the whole wave starts inside',color='r',ha='right',va='bottom',fontsize=8); a.plot([L0-13,L0+13],[.2,.2],'--',color='0.35',lw=1.2); a.text(L0+13.4,.41,'about 0.2 in print, 47 events (0.4 in its own unit)',fontsize=8,color='0.25',va='center'); a.plot([L0+13,L0+13.3],[.2,.375],color='0.35',lw=.6)
        a.plot([L0-13,L0+13],[o['limit'][98]]*2,ls=(0,(4,1.5)),color=c,lw=1.1); a.text(L0+13.4,.23,'same freedom, 42 mergers: %.2f'%o['limit'][98],fontsize=8,color=c,va='center'); a.plot([L0+13,L0+13.3],[o['limit'][98],.215],color=c,lw=.6); a.axvline(L0,color='k',ls=':',lw=.9); a.text(L0+.3,.0335,'Planck length',fontsize=8); a.set_yscale('log'); a.set_ylim(.03,1.6); a.set_yticks([.03,.05,.1,.2,.4,1]); a.set_yticklabels(['0.03','0.05','0.1','0.2','0.4','1']); a.minorticks_off(); a.text(.012,.06,t,transform=a.transAxes,va='bottom',fontsize=9.5,weight='bold'); a.set_ylabel('size of first echo, 90% limit')
    ax[0].legend(frameon=False,fontsize=8,loc='lower right',ncol=3,bbox_to_anchor=(1,1.0)); ax[1].set_xlim(x[0],x[-1]); ax[1].set_xlabel('proper distance of the surface from the horizon, log$_{10}$ (metres)'); f.tight_layout(pad=.5); f.savefig(W+'fig_map.pdf'); f.savefig(W+'fig_map.png',dpi=130)
def fig_events():
    f,ax=plt.subplots(1,2,figsize=(7.2,2.75),gridspec_kw=dict(width_ratios=[1.75,1])); a=ax[0]; n='GW250114_082203'; z=np.load(W+f'sealed/{n}.npz'); J=S.INFO[n]; t=z['trace_t0']+np.arange(len(z['trace_p']))/M.FS
    for k,c,l in (('p','C0','sign +'),('m','C2','sign $-$')): a.plot(t*1e3,abs(z['trace_'+k])/J['rho']['int+'],color=c,lw=.8,label=l)
    s=1/J['rho']['int+']; a.axhspan(0,s*2.448,color='0.88',lw=0); a.axhline(.3,color='r',lw=1,ls='--'); a.text(415,.305,'an echo of 0.3 of the full size would peak here',color='r',fontsize=8,ha='right',va='bottom'); T=J['dt_planck']*1e3; a.axvline(T,color='k',ls=':',lw=.9); a.text(T+3,.26,'Planck length',fontsize=8); a.set_xlim(30,420); a.set_ylim(0,.4); a.set_xlabel('time after the merger (ms)'); a.set_ylabel('size of best-fitting echo'); a.legend(frameon=False,fontsize=8,loc='upper left',ncol=2); a.set_title('(a) GW250114, the loudest event',fontsize=9)
    b=a.secondary_xaxis('top',functions=(lambda ms:L0+(T-ms)/(T-M.delay(J['a'],J['M'],1.)*1e3),lambda d:T-(d-L0)*(T-M.delay(J['a'],J['M'],1.)*1e3))); b.set_xticks([-50,-40,-30,-20,-10,0]); b.set_xlabel('log$_{10}$ distance (m)',fontsize=8); b.tick_params(labelsize=8); a.set_title('(a) GW250114, the loudest event',fontsize=9,pad=4)
    a=ax[1]
    for fam,mk,c,l in (('int+','o','C0','sign +'),('int-','s','C2','sign $-$')): p=np.sort(list(r[fam]['events'].values())); q=(np.arange(len(p))+.5)/len(p); a.plot(q,p,mk,ms=3.2,color=c,mfc='none' if mk=='s' else c,label=l)
    n_=len(p); from_=__import__('scipy.stats',fromlist=['beta']).beta; i=np.arange(1,n_+1); a.fill_between(q,from_.ppf(.05,i,n_-i+1),from_.ppf(.95,i,n_-i+1),color='0.88',lw=0,label='90% of noise'); a.plot([0,1],[0,1],'k-',lw=.7); a.set_xlabel('rank expected from noise'); a.set_ylabel('chance of noise, each event'); a.set_title('(b) 42 mergers, Planck length',fontsize=9); a.legend(frameon=False,fontsize=8,loc='upper left',handletextpad=.3); a.set_xlim(0,1); a.set_ylim(0,1); f.tight_layout(pad=.5); f.savefig(W+'fig_events.pdf'); f.savefig(W+'fig_events.png',dpi=130)
def tables():
    with open(W+'events.csv','w') as h:
        h.write('event,detectors,loudness_of_merger,final_mass_redshifted_suns,mass_05,mass_95,final_spin,spin_05,spin_95,echo_time_planck_ms,loudness_of_full_echo,chance_plus,chance_minus\n')
        for n in S.NM: J=S.INFO[n]; P=M.post(n); a=np.percentile(P['a'],[50,5,95]); m=np.percentile(P['M'],[50,5,95]); h.write('%s,%s,%.1f,%.1f,%.1f,%.1f,%.3f,%.3f,%.3f,%.1f,%.1f,%.3f,%.3f\n'%(n,J['dets'].__str__().replace("'",'').strip('[]').replace(', ','+'),J['snr'],*m,*a,J['dt_planck']*1e3,J['rho']['int+'],r['int+']['events'][n],r['int-']['events'][n]))
    with open(W+'catalogues.csv','w') as h:
        h.write('case,size,observed_T,then_4000_values_of_T_in_artificial_catalogues\n')
        for fam in ('int+','int-'):
            T=S.stack(fam,S.NM); ob=sum(np.load(W+f'sealed/{n}.npz')[fam][:,0] for n in S.NM)
            for nm,i in (('planck',26),('time_free_15',97),('distance_free',98)):
                for j,A in enumerate(M.AG): h.write('%s_%s,%.2f,%.4f,'%(nm,'plus' if fam[-1]=='+' else 'minus',A,ob[i])+','.join('%.3f'%v for v in T[i,j])+'\n')
if __name__=='__main__': fig_map(); fig_events(); tables(); print('RESULT figures and tables',len(S.NM))
