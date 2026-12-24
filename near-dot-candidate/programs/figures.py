# makes the two figures of the paper and the finding charts from ../data and ../tables. usage: python figures.py
import csv,json,os,sys,math,numpy as np
H0=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H0+'/check'); D=H0+'/../'
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':8,'font.family':'serif','axes.linewidth':.6,'pdf.fonttype':42})
from lines import rd,OB,C
import habs as H
from colours import sed,E
COL={'A':'crimson','B':'darkorange','J1022':'navy','J1717':'steelblue','J1025':'teal'}; LAB={'A':'J2348+4012','B':'J0517-5512','J1022':'known: J1022+0841','J1717':'known: J1717+3807','J1025':'known: J1025+1402'}
def light(a,names,ref=.72):
    for n in names:
        p=sed(n); l=np.array([x for x,_ in p]); y=np.array([v for _,v in p]); y/=np.exp(np.interp(np.log(ref),np.log(l),np.log(y))); a.plot(l,y,('o-' if n in'AB' else 's--'),c=COL[n],lw=1.6 if n in'AB' else .9,ms=4 if n in 'AB' else 3,label=LAB[n])
    a.set_xscale('log'); a.set_yscale('log'); a.axvline(.3645,c='.7',ls=':',lw=.7); a.set_xlabel('wavelength at the source (µm)'); a.set_ylabel(r'$\nu F_\nu$ (1 at 0.72 µm)'); a.set_xticks([.1,.2,.5,1,2,5,10,20]); a.set_xticklabels(['0.1','0.2','0.5','1','2','5','10','20']); a.legend(frameon=False,fontsize=6.8)
G={}
for r in csv.DictReader(open(D+'data/gaia_spectra.csv')): G.setdefault((r['object'][:5] if r['object'][0]=='J' else r['object'],r['part']),[]).append((float(r['wavelength_nm']),float(r['flux_W_m2_nm'])))
def gaia(a,n,z,title):
    b,r=np.array(G[(n,'BP')]),np.array(G[(n,'RP')]); m=np.median(r[(r[:,0]>700)&(r[:,0]<940),1]); b=b[(b[:,0]>420)&(b[:,0]<646)]; r=r[(r[:,0]>=646)&(r[:,0]<955)]; a.plot(b[:,0],b[:,1]/m,c='tab:blue',lw=1); a.plot(r[:,0],r[:,1]/m,c='tab:red',lw=1); a.set_ylim(-1.2,13.5); a.axhline(0,c='.8',lw=.5)
    for L,t in((486.27,r'H$\beta$'),(500.82,'[O III]'),(656.46,r'H$\alpha$')): a.axvline(L*(1+z),c='.6',lw=.5,ls=':'); a.text(L*(1+z)+(3 if t!=r'H$\beta$' else -4),11.2,t,fontsize=6.5,ha='left' if t!=r'H$\beta$' else 'right')
    a.set_title(title,fontsize=7.6,loc='left')
def fig1():
    f=plt.figure(figsize=(7.2,4.15)); a=f.add_axes([.075,.10,.40,.85]); light(a,('J1022','J1717','J1025','A')); a.set_ylim(.07,14)
    DD=[H.load(o,'with') for o in OB]; m1,q1=H.fit(DD,'GG','abs'); m0,q0=H.fit(DD,'GG','none'); print('fit',m0['chi2'],m1['chi2'],m1['n'],m1['vabs'])
    for i,o in enumerate(OB):
        ax=f.add_axes([.55,.695-.2975*i,.435,.255]); w,fl,iv,h=rd(o); v=(w/(1+H.Z)/H.L0-1)*C; k=abs(v)<3200; ax.plot(v[k],fl[k],drawstyle='steps-mid',c='k',lw=.7); b=k&(iv<=0); ax.plot(v[b],fl[b],'.',c='.55',ms=4,label='masked in the LAMOST file'); x=np.linspace(-3200,3200,900)
        for q,k2,m,cc,la in((q0,'none',m0,'b','no absorption'),(q1,'abs',m1,'r','with absorption')): bb,na=H.model(x,q,'GG',k2); A=m['amp'][i]; ax.plot(x,A[0]*(bb+na)+A[1]+A[2]*x/5000,c=cc,lw=.9,ls='--' if k2=='none' else '-',label=la)
        top=fl[k&(abs(v)>250)&(abs(v)<3000)]; ax.set_ylim(-.5,np.percentile(top,97)*1.5); vs=(7966.84*(1-h['HELIO_RV']/C)/(H.L0*(1+H.Z))-1)*C; ax.axvline(vs,c='g',lw=.8,ls=':'); d=h['DATE-OBS'][:10].split('-'); ax.text(.02,.85,'%d Nov %s, file %s'%(int(d[2]),d[0],o),fontsize=6.4,transform=ax.transAxes); ax.set_xlim(-3200,3200); ax.tick_params(labelbottom=(i==2))
        if i==0: ax.legend(fontsize=6,loc='upper right',frameon=False)
        if i==1: ax.set_ylabel('flux (LAMOST units)')
        if i==2: ax.set_xlabel(r'velocity from H$\alpha$ at $z=0.2149$ (km s$^{-1}$)')
    for e in('pdf','png'): f.savefig(D+'figures/candidate_a.'+e,dpi=200)
def fig2():
    f=plt.figure(figsize=(7.2,3.75)); a=f.add_axes([.075,.115,.40,.84]); light(a,('J1022','B')); a.set_ylim(.07,9)
    axs=[]
    for i,(n,z,t) in enumerate((('J1022',.2228,'known near dot J1022+0841, z = 0.223'),('B',.191,'J0517-5512, z = 0.19 if the line is H-alpha'),('A',.2149,'J2348+4012, z = 0.2149'))): ax=f.add_axes([.55,.715-.3*i,.435,.205]); gaia(ax,n,z,t); ax.set_ylabel('flux' if i==1 else ''); ax.tick_params(labelbottom=(i==2))
    ax.set_xlabel('observed wavelength in Gaia\'s spectra (nm)')
    for e in('pdf','png'): f.savefig(D+'figures/candidate_b.'+e,dpi=200)
def charts():
    S=json.load(open(D+'data/chart_stars.json')); f,ax=plt.subplots(1,2,figsize=(7.2,3.9))
    for a,(n,ra,de) in zip(ax,(('J2348+4012',357.187222,40.202827),('J0517-5512',79.256940,-55.207974))):
        for s in S['A' if n[1]=='2' else 'B']:
            x,y,g=(float(s['ra'])-ra)*math.cos(math.radians(de))*60,(float(s['dec'])-de)*60,float(s['g'])
            if abs(x)<2 and abs(y)<2: a.plot(x,y,'k.',ms=max(1.2,(21.5-g)*1.35))
        a.plot([.12,.4],[0,0],'r',lw=1); a.plot([0,0],[.12,.4],'r',lw=1); a.set_xlim(2,-2); a.set_ylim(-2,2); a.set_aspect('equal'); a.set_title('%s  RA %.5f  Dec %+.5f'%(n,ra,de),fontsize=8); a.set_xlabel('arcmin, east to the left'); 
    ax[0].set_ylabel('arcmin, north up'); f.suptitle('Finding charts drawn from Gaia positions (stars to G = 20.8); the object is at the corner of the red marks',fontsize=7.5); f.tight_layout()
    for e in('pdf','png'): f.savefig(D+'figures/finding_charts.'+e,dpi=170)
if __name__=='__main__': fig1(); fig2(); charts(); print('RESULT figures done')
