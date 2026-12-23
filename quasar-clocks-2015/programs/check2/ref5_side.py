import sys,json,csv,glob,numpy as np; sys.path.insert(0,'check2'); import ref2_core as r
rs=lambda x:1.4826*np.median(abs(x-np.median(x)))
# 1 phase against fits to the real CRTS data (Jadamba), 34 objects, and PG 1302 raw CRTS
d=[]
for q in csv.DictReader(open(glob.glob('data/other_records/jadamba/gaia*/preregistration/frozen_params.csv')[0])):
    if q['sample'].startswith('Graham') and q['disc_survey']=='CRTS':
        e=r.EPH[int(q['cand_id'][4:])]; P=float(e['P']); PJ=float(q['period_d']); tj=float(q['sin_t_brightest_mjd']); f=lambda T:((T-float(e['tmax']))/P-(T-tj)/PJ+.5)%1-.5; d.append((f((float(q['disc_t_first'])+float(q['disc_t_last']))/2),float(q['sin_semi_amp'])/float(e['A'])))
d=np.array(d); print('CRTS fits by Jadamba n=%d: phase diff median %.3f rsd %.3f max %.3f; amplitude ratio (shrunk by their noise model) %.2f'%(len(d),np.median(d[:,0]),rs(d[:,0]),abs(d[:,0]).max(),np.median(d[:,1])))
a=np.array([[float(x['MJD']),float(x['Mag']),float(x['Magerr'])] for x in csv.DictReader(open('data/crts/G15_063_first.csv'))]); e=r.EPH[63]; w=2*np.pi*(a[:,0]-float(e['tmax']))/float(e['P']); H=np.c_[np.ones(len(a)),-np.cos(w),-np.sin(w)]; p=np.linalg.lstsq(H,a[:,1],rcond=None)[0]; print('PG1302 raw CRTS n=%d MJD %.0f-%.0f: at drawn P,Tm: in phase %.3f, quarter %.3f, drawn A %.3f'%(len(a),a[:,0].min(),a[:,0].max(),p[1],p[2],float(e['A'])))
# 4 match: G vs V, overlap Gaia/ZTF
V={int(l.split('\t')[0]):float(l.split('\t')[5]) for l in open('data/graham15.tsv') if l[:8].strip().isdigit()}
dg=np.array([r.TG['G15_%03d'%n]['G']-V[n] for n in range(1,112)]); print('Gaia G - Graham V: median %.2f rsd %.2f, beyond 0.6 mag:'%(np.median(dg),rs(dg)),[(n+1,round(x,2)) for n,x in enumerate(dg) if abs(x)>.6])
cc=[]
for n in range(1,112):
    dd=r.new('G15_%03d'%n); t,y,_,k=dd
    if len(np.unique(k))<2: continue
    g=k==0; z=k==1; P=[(y[g][i],y[z][j]) for i in range(g.sum()) for j in [np.argmin(abs(t[z]-t[g][i]))] if abs(t[z][j]-t[g][i])<15]
    if len(P)>=6: P=np.array(P); s=np.polyfit(P[:,0],P[:,1],1)[0]; cc.append((n,len(P),np.corrcoef(P.T)[0,1],np.ptp(P[:,0]),np.median(P[:,1]-P[:,0])))
C=np.array(cc); big=C[C[:,3]>.2]; print('Gaia/ZTF overlap: objects %d, median correlation %.2f; with range > 0.2 mag: %d, median %.2f, below 0.5:'%(len(C),np.median(C[:,2]),len(big),np.median(big[:,2])),[(int(x[0]),int(x[1]),round(x[2],2)) for x in big if x[2]<.5],'| offset outliers:',[(int(x[0]),round(x[4],2)) for x in C if abs(x[4]-np.median(C[:,4]))>.7])
t_end=[r.new('G15_%03d'%n)[0].max() for n in range(1,112)]; print('last new date: max %.0f, median %.0f'%(max(t_end),np.median(t_end)))
# 6 gravitational waves: direct sum of the 111 objects
G,c,Ms,Mpc,yr=6.674e-11,2.998e8,1.989e30,3.0857e22,3.156e7
def Dc(z): x=np.linspace(0,z,400); return np.trapezoid(1/np.sqrt(.3*(1+x)**3+.7),x)*2.998e5/70*Mpc
rows=[]
for l in open('data/graham15.tsv'):
    if l[:8].strip().isdigit():
        f=l.split('\t'); 
        try: m=float(f[7])
        except ValueError: m=np.nan
        rows.append((int(f[0]),float(f[4]),float(f[6]),m))
R=np.array(rows); print('objects with a mass',np.isfinite(R[:,3]).sum(),'median log M %.2f'%np.nanmedian(R[:,3])); M=np.where(np.isfinite(R[:,3]),R[:,3],np.nanmedian(R[:,3]))
f0=2/(R[:,2]*86400); T=16*yr; b=np.floor(f0*T+.5); lnB=json.load(open('data/mix_open.json'))['lnB']
for nm,dm in(('masses as published',0.),('minus 0.3 dex',-.3),('minus 0.5 dex',-.5)):
    for q in(1.,.5,.1):
        Mc=10**(M+dm)*Ms*(q/(1+q)**2)**.6; h2=32/5*(G*Mc)**(10/3)*(np.pi*f0*(1+R[:,1]))**(4/3)/c**8/np.array([Dc(z) for z in R[:,1]])**2
        hc2=lambda fk:(2.4e-15)**2*(fk*yr)**(-4/3); u=np.unique(b); num=sum(h2[b==k].sum() for k in u); den=sum(hc2(k/T)/k for k in u)     # power per bin h^2 = hc^2 df/f = hc^2/k
        s=np.sort(h2)[::-1]; print(nm,'q=%.1f: sum of h^2 of the 111 / measured power in their bins (%d bins, %.0f-%.0f nHz) = %.2f; ten loudest carry %.0f percent; loudest'%(q,len(u),1e9*u.min()/T,1e9*u.max()/T,num/den,100*s[:10].sum()/s.sum()),[int(R[i,0]) for i in np.argsort(-h2)[:5]])
