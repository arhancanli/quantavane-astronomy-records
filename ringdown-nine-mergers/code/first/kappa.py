# how does the LVK ringdown deviation switch on after the peak? compare pSEOBNRv4HM_PA (deviation) with SEOBNRv4HM_PA-like GR run
import lal,lalsimulation as L,numpy as np
from scipy.optimize import curve_fit
def wf(m1,m2,c1,c2,df,dt,ap):
    d=lal.CreateDict(); ma=L.SimInspiralCreateModeArray(); L.SimInspiralModeArrayActivateMode(ma,2,2); L.SimInspiralWaveformParamsInsertModeArray(d,ma)
    if df is not None:
        L.SimInspiralWaveformParamsInsertDOmega220(d,df); L.SimInspiralWaveformParamsInsertDTau220(d,dt)
    hp,hc=L.SimInspiralChooseTDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,c1,0,0,c2,1e9*lal.PC_SI,0,0,0,0,0,1/16384,20,20,d,ap)
    h=hp.data.data-1j*hc.data.data; t=float(hp.epoch)+np.arange(len(h))/16384; return t,h
def g(t,k,): return t-(1-np.exp(-k*t))/k
if __name__=='__main__':
    aps=[a for a in dir(L) if a.startswith('pSEOBNR')]; print(aps)
    ap=getattr(L,'pSEOBNRv4HM_PA')
    for m1,m2,c1,c2 in [(38,33,0,0),(45,25,.3,.1),(60,40,-.2,.2),(36,30,.5,.5)]:
        M=(m1+m2)*lal.MTSUN_SI; t0,h0=wf(m1,m2,c1,c2,0.,0.,ap); i0=np.argmax(abs(h0))
        for df,dt in [(0,.3),(0,-.3),(.1,0),(-.1,0),(0.05,.5)]:
            t1,h1=wf(m1,m2,c1,c2,df,dt,ap); i1=np.argmax(abs(h1)); n=int(.045*16384)
            r=np.log(np.abs(h1[i0+0:i0+n])/np.abs(h0[i0:i0+n])) if len(h1)>=i0+n and len(h0)>=i0+n else None
            if r is None: n=min(len(h0),len(h1))-i0-5; r=np.log(np.abs(h1[i0:i0+n])/np.abs(h0[i0:i0+n]))
            ph=np.unwrap(np.angle(h1[i0:i0+n]*np.conj(h0[i0:i0+n]))); x=np.arange(n)/16384/M; k=x<60
            fin=np.polyfit(x[(x>35)&(x<60)],r[(x>35)&(x<60)],1); finp=np.polyfit(x[(x>35)&(x<60)],ph[(x>35)&(x<60)],1)
            # offset of the asymptote = 1/kappa
            print(m1,m2,c1,c2,df,dt,'peakshift',i1-i0,'pre-peak diff %.1e'%np.max(np.abs(h1[:i0]-h0[:i0])/abs(h0[i0])),'amp slope %.4f/M asymptote offset %.1f M'%(fin[0],-fin[1]/fin[0] if abs(fin[0])>1e-4 else np.nan),'phase slope %.4f/M offset %.1f M'%(finp[0],-finp[1]/finp[0] if abs(finp[0])>1e-4 else np.nan))
