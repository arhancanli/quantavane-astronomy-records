"""Referee: fit the discovery hazard per cell from the real 2025-26 near-Earth finds, test it by size, lay it over interstellar objects, fold everything."""
import sys,json; import importlib.util as iu, numpy as np; from scipy.stats import poisson
B=sys.argv[1]; sp=iu.spec_from_file_location('ref_neo',B+'/code/ref_neo.py'); N=iu.module_from_spec(sp); sp.loader.exec_module(N); L10=np.log(10)
nc=(N.nv*N.no,N.ne,N.nd); R=np.load(B+'/data/real.npz'); H,good=R['H'],R['good']; ok,c1,ce,cd=N.cells(R['V'],R['om'],R['el'],R['dec']); ys=R['ys']
known={}   # designated before 2025
import re
Y=[];HH=[]
for r in N.rows:
    m=re.search(r'\b([12]\d{3}) [A-HJ-Y][A-Z]',r[0]); 
    if r[8]: HH.append(float(r[8])); Y.append(int(m.group(1)) if m else 1990)
Y,HH=np.array(Y),np.array(HH)
POP=lambda h: 10**np.interp(h,[15,17.75,20,22,23,25,28],[1.75,2.97,3.72,4.40,4.79,5.62,7.08])   # near-Earth population, cumulative (Harris and Chodas 2021, NEOMOD 3: 20,000 above 140 m, H 22)
YR=(N.np.datetime64('2026-12-20')-np.datetime64('2025-01-01')).astype(int)/365.25
bins=[(17,19),(19,20),(20,21),(21,22),(22,23),(23,24),(24,25),(25,26),(26,27),(27,28)]; hist={(17,19),(19,20),(20,21),(21,22)}
def load(lo,hi,h=''): z=np.load(B+'/data/neo_%g_%g%s.npz'%(lo,hi,h)); return z['J'].astype(int),z['D'].astype(int),z['C'].astype(int),int(z['n'])
split=lambda C:(C//(N.ne*N.nd),C//N.nd%N.ne,C%N.nd)
def surv(J,D,x,n):
    "chance of discovery in each object-day, objects sorted by day: x = hazard of the row"
    o=np.lexsort((D,J)); x=x[o]; cs=np.cumsum(x); j=J[o]; first=np.r_[True,j[1:]!=j[:-1]]; base=np.maximum.accumulate(np.where(first,cs-x,-1)); before=cs-x-base; p=np.exp(-before)*(1-np.exp(-x)); out=np.empty_like(p); out[o]=p; return out
data={}; 
for b in bins:
    J,D,C,n=load(*b); k=(HH>=b[0])&(HH<b[1]); pop=POP(b[1])-POP(b[0]); kn=(k&(Y<2025)).sum(); unk=max(.02,1-kn/pop); data[b]=(J,D,C,n,pop,unk)
def fit(use,hw,it=60):
    "hw = weight of each simulated object (still unknown); returns hazard tables"
    a=np.full(nc[0],.02); g=np.ones(N.ne); d=np.ones(N.nd); obs=np.zeros(nc[0]);oe=np.zeros(N.ne);od=np.zeros(N.nd)
    for b in use:
        k=(H>=b[0])&(H<b[1])&ok&good; w=((H>=b[0])&(H<b[1])).sum()/max(1,((H>=b[0])&(H<b[1])&good).sum())/YR; np.add.at(obs,c1[k],w); np.add.at(oe,ce[k],w); np.add.at(od,cd[k],w)
    for t in range(it):
        for which in range(3):
            pr=[np.zeros(nc[0]),np.zeros(N.ne),np.zeros(N.nd)]
            for b in use:
                J,D,C,n,pop,unk=data[b]; i,j,l=split(C); p=surv(J,D,a[i]*g[j]*d[l],n)*hw[b][J]*pop/n/(720/365.25); np.add.at(pr[which],(i,j,l)[which],p)
            tgt=(obs,oe,od)[which]; f=(tgt+.05)/(pr[which]+.05); f=np.clip(f,.3,3)
            if which==0: a=np.clip(a*f,1e-7,1.5)
            elif which==1: g=np.clip(g*f,1e-4,5)
            else: d=np.clip(d*f,1e-4,5)
    return a,g,d
def predict(b,h,hw): J,D,C,n,pop,unk=data[b]; i,j,l=split(C); return (surv(J,D,h[0][i]*h[1][j]*h[2][l],n)*hw[J]).sum()*pop/n/(720/365.25)
def weights(h):
    "chance that a simulated object was still unknown in 2025: own ten-year history with the same hazard, scaled to the real unknown share"
    from scipy.optimize import brentq; W={}
    for b in bins:
        J,D,C,n,pop,unk=data[b]
        if b not in hist or h is None: W[b]=np.full(n,unk); continue
        J2,D2,C2,_=load(*b,'_hist'); i,j,l=split(C2); x=np.zeros(n); np.add.at(x,J2,5*h[0][i]*h[1][j]*h[2][l]); f=lambda s: np.exp(-s*x).mean()-unk; s=brentq(f,1e-6,200) if f(200)<0 else 200; W[b]=np.exp(-s*x)
    return W
def isoexp(kin,Hx,h,recog=None):
    z=np.load(B+'/data/iso_%s_%g.npz'%(kin,Hx)); J,D,C=z['J'].astype(int),z['D'].astype(int),z['C'].astype(int); i,j,l=split(C); p=surv(J,D,float(z['st'])*h[0][i]*h[1][j]*h[2][l],int(z['n'])); m=np.zeros(N.no); np.add.at(m,i%N.no,p); return float(p.sum()*z['w']),m/m.sum(),(p>0).sum()
if __name__=='__main__':
    use=bins[4:]; W0=weights(None); h=fit(use,W0); W=weights(h); act={b:((H>=b[0])&(H<b[1])).sum()/YR for b in bins}
    print('control by size. fit on H 22 to 28 only; H 17 to 22 is a forecast.  bin | population | unknown share | predicted a year | real a year | ratio'); rat={}
    for b in bins: p=predict(b,h,W[b]); rat[b]=p/act[b]; print('  %d-%d %9.0f %.2f %7.0f %7.0f %.2f'%(b[0],b[1],data[b][4],data[b][5],p,act[b],p/act[b]))
    h2=fit(bins[1:],W); print('fit on H 19 to 28:',' '.join('%d-%d %.2f'%(b[0],b[1],predict(b,h2,W[b])/act[b]) for b in bins))
    print('hazard a day, rows V bins',N.VB.tolist(),'columns rate bins',N.OB.tolist()); print(np.array2string(h2[0].reshape(N.nv,N.no),precision=3,suppress_small=True,max_line_width=150)); print('elongation',np.round(h2[1],2),'declination',np.round(h2[2],2))
    np.savez(B+'/data/hazard.npz',a=h[0],g=h[1],d=h[2],a2=h2[0],g2=h2[1],d2=h2[2])
