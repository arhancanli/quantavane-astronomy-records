"""(a) ln B of the real spectra (program B) against published tables; (b) telescope time by hand: chi2 gain of DMS per visit"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,numpy as np; sys.path.insert(0,ROOT+'B'); import ref_life as F
from scipy.stats import norm
D=F.D; L=F.R+'B/lab/'
def real(p,v='gas'): q=np.load(L+f'run_{p}_{v}.npz'); return dict(zip([str(x) for x in q['names']],q['o'][0][:,:,0].T))
if 'a' in sys.argv[1]:
    r=real('TOI-270d'); X=[];Y=[]; al={'Methylacrylonitrile':'Methacrylonitrile','Ethyl benzene':'Ethylbenzene','13-Butadiene':'1,3-Butadiene','Dimethyl disulfide':'DMDS','Dimethyl sulfide':'DMS (own chart)','Methanethiol':'CH3SH'}
    for l in open(D+'table4_270d.csv'):
        n,f,a,b=l.strip().split('|'); n=al.get(n,n)
        if n in r and b!='None': X+=list(r[n]); Y+=[float(a),float(b)]
    X,Y=np.array(X),np.array(Y); print('TOI-270 d against table 4: molecules',len(X)//2,'corr %.2f rms %.2f'%(np.corrcoef(X,Y)[0,1],np.sqrt(((X-Y)**2).mean())))
    pub={'K2-18b':{'Chloroethane':'2.1-8.0 (5 red.)','DMS (own chart)':'2.2 2.6','DMDS':'1.8 .','Diethyl sulfide':'2.1'},'TOI-270d':{'Isobutene':'2.3 4.3','Benzonitrile':'3.4 5.3','Methacrylonitrile':'2.5 3.2'},'TOI-732c':{'Cyclohexane':'4.3 6.2','3-Methylpentane':'3.7 4.3','2-Butene':'3.3 5.0','Isobutene':'2.3 4.8','Chloroethane':'2.4 2.4'}}
    for p in pub: r=real(p); print(p,[(n,'mine',list(np.round(r[n],1)),'published',v) for n,v in pub[p].items() if n in r])
if 'b' in sys.argv[1]:
    s=F.Search('K2-18b','gas'); lib=F.library(s.nu); ix=np.round((s.nu-815)/.004).astype(int); ch4=F.lines(['ch4_mir'],'CH4')[ix].astype(float); co2=F.lines(['iso7'],'CO2')[ix].astype(float); e=s.S[0][:,3]; w=1/e**2; rng=np.random.default_rng(4); K=1500
    rho=.837
    for T in(250,350,420):
        g=6.674e-11*8.63*5.972e24/(2.56*6.371e6)**2; mu=2.3*.985+16*.01; A=2e6*2.56*6.371e6*(1.381e-23*T/(mu*1.661e-27*g))/(.44*6.957e8)**2
        cia=np.exp(np.interp(s.nu,[815,1000,1300,1600,2010],np.log([4e-26,2e-26,8e-27,2e-27,4e-28])))
        for x in(5e-4,):
            sig=lib['DMS (own chart)']; f=lambda y:A*np.log(cia+.01*ch4+5e-4*co2+y*sig).reshape(s.n,s.m).mean(1); t=f(x); t0=f(0.); t=t-(t*w).sum()/w.sum(); dif=t-t0
            # chi2 gain left after level, CH4 and CO2 shapes of any strength are fitted
            B=np.stack([np.ones(s.n),t0],1)/e[:,None]; Q,_=np.linalg.qr(B); y=t/e; y=y-Q@(Q.T@y); g1=(y*y).sum(); o=[]
            for n in(1,2,3,4,6,8,12,16):
                z=rng.standard_normal((3,K,s.n)); m=[]
                for i in(0,1): er=s.S[i][:,3]/np.sqrt(n); Yy=t+er*(np.sqrt(rho)*z[0]+np.sqrt(1-rho)*z[1+i]); m.append(s.ev(s.tmpl(sig),Yy,er)[0]-s.ev(s.tmpl(),Yy,er)[0])
                o.append((n,round(float((np.min(m,0)>=2).mean()),2)))
            print('T %d K: %.0f ppm per e-fold, DMS adds %.0f ppm peak to trough; chi2 gain left per visit %.1f; ln B>=2 in both, by number of visits:'%(T,A,np.ptp(dif),g1),o,flush=True)
