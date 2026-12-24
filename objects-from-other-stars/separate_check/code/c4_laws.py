"""Tools: size laws over a reach, folded chances. Own code. Also: what the upper end of the law (H_r 23 in Dorsey et al., 25 in the paper) does. argv: the folder of this release"""
import sys,json,numpy as np; from scipy.stats import norm
QQ=(2.5,2.8,3.,3.5,4.); DOR={2.5:514,2.8:244,3.:168,3.5:87.1,4.:58.6}; U=norm.ppf((np.arange(2000)+.5)/2000)
def expect(HI,Y,q,n=.1,lo=5.25,hi=25.,H0=22.25):
    "finds for n per cubic au brighter than H_V=H0, diameters D^-q cumulative index q-1 -> dN/dH ~ 10^(aH), a=(q-1)/5"
    a=(q-1)/5; h=np.arange(lo,hi,.01)+.005; y=np.interp(h,HI,np.log(Y)); s=(np.log(Y[1])-np.log(Y[0]))/(HI[1]-HI[0]); y=np.where(h<HI[0],np.log(Y[0])+s*(h-HI[0]),y); return float((n*a*np.log(10)*10**(a*(h-H0))*np.exp(y)).sum()*.01)
def none(x,err=1.65,k=0):
    m=x*np.exp(np.log(err)*U); return float(np.mean(np.exp(-m) if k==0 else np.exp(-m)*(1+m+m*m/2)))
def limit(x,err=1.65):
    lo,hi=1e-4,1e4
    for _ in range(60):
        t=np.sqrt(lo*hi); lo,hi=(t,hi) if none(x*t,err)>.05 else (lo,t)
    return .1*hi
def slope(HI,Y,err=1.65,k=0,**kw):
    g=np.arange(2.3,4.51,.02); p=[none(expect(HI,Y,q,**kw),err,k) for q in g]; r=[g[i] for i in range(len(g)) if p[i]>.05]; return float(r[0]) if r else 9.
if __name__=='__main__':
    d=json.load(open(sys.argv[1]+'/third_program/data/final.json')); 
    for nm in ('main','amendment3','amendment2','frozen'):
        HI,Y=np.array(d[nm]['H']),np.array(d[nm]['R'])
        for lab,kw in (('law H 5 to 25 (V), as in the paper',dict(lo=5.)),('law H_r 5 to 23, as summed by Dorsey',dict(hi=23.25))):
            x=[expect(HI,Y,q,**kw) for q in QQ]; print('%-10s %-36s expected'%(nm,lab),np.round(x,2),'none',['%.2g'%none(v) for v in x],'two',['%.2g'%none(v,k=2) for v in x],'Rubin limit',[round(limit(v)*DOR[q],1) for q,v in zip(QQ,x)],'slope %.2f'%slope(HI,Y,**kw))
    HI,Y=np.array(d['main']['H']),np.array(d['main']['R']); print('error factor against chance at q 3 (expected 6.9 -> ',round(expect(HI,Y,3.,hi=23.25),2),'):',{e:round(none(expect(HI,Y,3.,hi=23.25),e),3) for e in (1.23,1.65,2.,2.5,3.)})
    print('fall of expected finds needed for chance 0.05 at q 3: factor',round(expect(HI,Y,3.)/(next(v for v in np.arange(1,20,.01) if none(v)<=.05)),2)); print('expected needed for 0.05: error 1.65 -> %.2f, 2.0 -> %.2f'%(next(v for v in np.arange(1,20,.01) if none(v)<=.05),next(v for v in np.arange(1,20,.01) if none(v,2.)<=.05)))
