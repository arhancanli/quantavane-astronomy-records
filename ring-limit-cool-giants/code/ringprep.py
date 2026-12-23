"""From stored light curve to folded transit, same steps for real transits (off=0) and quiet stretches (off != 0, transit planted)."""
import numpy as np
def box(dt,T,dep): x=np.abs(dt)/T; return -dep*np.clip((.5-x)/.09+.5,0,1)
def prep(L,r,off=0.,plant=None,ttv=None,T14=None,only=None):
    t,f,s,c=L['t'],L['f'].astype(float),L['s'],L['c']; T=(r.T14h/24) if T14 is None else T14; W=max(1.25*T,.62*T+.25); Z=2454833. if r.src=='kepler' else 2457000.; T0,P=r.T0-Z,r.pl_orbper; dep=(r.k0**2)*1.15; n=np.unique(np.round((t-T0)/P)).astype(int); O=[]; TT={}
    for m in n:
        tc=T0+m*P+(ttv[m] if ttv is not None and m in ttv else 0.); lo=.1+.6*T; g=np.abs(t-tc)<W+(lo if ttv is None else 0)+abs(off)
        if g.sum()<15: continue
        tt,ff,cc=t[g],f[g],c[g]; med=np.median(ff)
        if ttv is None or m not in ttv:      # find the middle
            if ttv is not None: continue
            best=(1e99,0); dtg=np.arange(-lo,lo+.001,max(.004,T/60)); nn=np.median(np.abs(np.diff(ff)))*1.05+1e-7
            for d in dtg:
                x=tt-tc-d; a=np.abs(x)<W
                if (np.abs(x)<.45*T).sum()<.5*.9*T/(cc[0]/1440) or a.sum()<15: continue
                yy=ff[a]/med-1-box(x[a],T,dep); co=np.polyfit(x[a]/W,yy,2); q=np.mean(np.minimum(((yy-np.polyval(co,x[a]/W))/nn)**2,25)) 
                if q<best[0]: best=(q,d)
            if best[0]>1e98: continue
            TT[m]=best[1]; tc+=best[1]
        x=t-tc-off; g=np.abs(x)<W; x,ff,cc,ss=x[g],f[g].copy(),c[g],s[g]
        if off!=0:       # quiet stretch: keep away from the real transit
            if np.abs(off)<W+.62*T: continue
        if len(x)<15: continue
        cad=np.median(cc)/1440; inn=np.abs(x)<.62*T; nin=1.24*T/cad; nout=(W-.62*T)/cad
        if inn.sum()<.7*nin or (x[~inn]<0).sum()<.4*nout or (x[~inn]>0).sum()<.4*nout or (np.abs(np.abs(x)-.45*T)<.1*T).sum()<.7*.4*T/cad: continue
        if plant is not None: ff=ff*plant(x,cad)
        o=~inn; xo,yo=x[o]/W,ff[o]; md=np.median(yo); k=np.abs(yo-md)<6*1.4826*np.median(np.abs(yo-md))+1e-9
        def pf(d): 
            co=np.polyfit(xo[k],yo[k],d); return co,np.sum((yo[k]-np.polyval(co,xo[k]))**2)
        c1,r1=pf(1); c2,r2=pf(2); nk=k.sum(); co=c2 if nk*np.log(r2/nk)+np.log(nk)<nk*np.log(r1/nk) else c1
        y=ff/np.polyval(co,x/W); sg=1.4826*np.median(np.abs(yo[k]/np.polyval(co,xo[k])-1)); good=np.abs(y-1)<np.where(inn,.2,6*sg)
        O.append((x[good],y[good],np.full(good.sum(),sg),np.full(good.sum(),cad),m))
    if not O: return None,TT,0,W
    return O,TT,len(O),W
def fold(O,T,sel=None):
    G=[]; O=[o for i,o in enumerate(O) if sel is None or i%2==sel]
    for lo,hi in ((0,3.6),(3.6,15),(15,60)):
        Q=[o for o in O if lo<=o[3][0]*1440<hi]
        if not Q: continue
        x,y,s,c=(np.concatenate([q[i] for q in Q]) for i in range(4)); w=1/s**2; bw=max(4/1440,T/90); b=np.floor(x/bw).astype(int); b-=b.min(); n=np.bincount(b); W=np.bincount(b,w); g=n>0
        m=np.bincount(b,w*y)[g]/W[g]; d=np.abs(y-m[(np.cumsum(g)-1)[b]])/s<5; w=w*d; n=np.bincount(b,d.astype(float),len(g)); W=np.bincount(b,w,len(g)); g=n>=1; xx=np.bincount(b,w*x,len(g))[g]/W[g]; yy=np.bincount(b,w*y,len(g))[g]/W[g]; G.append((xx,yy,1/np.sqrt(W[g]),float(np.hypot(np.median(c),bw))))
    return G
