"""Runs the echo lines of the public code of arXiv:2201.00047 and 2301.00025 on a test merger and compares with the printed equations (3), (4).
 python hq_halfcheck.py waveform.py     waveform.py: from https://raw.githubusercontent.com/jahedabedi/pycbc/Boltzmann_echoes/pycbc/waveform/waveform.py (not part of this package)"""
import os,re,sys,numpy,numpy as np,lal,lalsimulation as ls
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; src=open(sys.argv[1] if len(sys.argv)>1 else D+'data/claimcode/waveform.py').read(); a=src.index("def get_td_Boltzmann_echoes_waveform3(template=None"); b=src.index("# add echoes to cpu_td",a); fn=src[a:b]
class TS:
    def __init__(s,x,delta_t=None,epoch=None): s.x=np.asarray(x); s.delta_t=delta_t; s.start_time=epoch
    def numpy(s): return s.x
def props(t,required_args=None,**k): return dict(k)
td_required_args=[]
def get_td_waveform(**k):
    hp,hc=ls.SimInspiralChooseTDWaveform(k['mass1']*lal.MSUN_SI,k['mass2']*lal.MSUN_SI,0,0,k['spin1z'],0,0,k['spin2z'],1e9*lal.PC_SI,0.,0,0,0,0,1/4096.,15.,20.,None,ls.IMRPhenomT); return TS(hp.data.data,hp.deltaT,float(hp.epoch)),TS(hc.data.data,hc.deltaT,float(hc.epoch))
TimeSeries=TS; exec(fn); M,af=230.,.65
kw=dict(imr_approximant='x',mass1=130.,mass2=110.,spin1x=0,spin1y=0,spin1z=.1,spin2x=0,spin2y=0,spin2z=.1,final_mass=M,final_spin=af,amplitude=1.,overall_phase=.7,la=0.,alpha=1,n_echoes=2)
hp,hc=get_td_Boltzmann_echoes_waveform3(**kw); h0,h0c=get_td_waveform(**kw); only,_=get_td_Boltzmann_echoes_waveform3(include_main_event='False',**kw); x=only.x; dt=hp.delta_t; n=len(x)
# printed formula on the same grid: positive frequencies x A e^{i phi}(R+R^2), real signal
h=np.zeros(n); h[:len(h0.x)]=h0.x; nz=np.nonzero(abs(h0.x+1j*0)>0)[0]; f=np.fft.rfftfreq(n,dt); H=np.fft.rfft(h); b_=np.sqrt(1-af**2); rp=1+b_; G=lal.MTSUN_SI; w=2*np.pi*f; TH=b_/rp/4/np.pi/(M*G); OH=af/2/rp/(M*G); d=4*M*G*((1+b_)/b_)*np.log(M*1.989e30/2.17647e-8); R=np.exp(-abs(w-2*OH)/2/TH-1j*w*d); e=np.fft.irfft(H*np.exp(.7j)*(R+R*R),n)
k=slice(len(h0.x)+200,n-200); c=np.fft.irfft(np.fft.rfft(np.where(np.arange(n)>len(h0.x),x,0))*np.conj(np.fft.rfft(np.where(np.arange(n)>len(h0.x),e,0))),n)
print('size of the echoes made by the code against the printed equations: rms ratio %.3f, best overlap %.4f'%(np.sqrt(np.sum(x[k]**2)/np.sum(e[k]**2)),abs(c).max()/np.sqrt(np.sum(x[k]**2)*np.sum(e[k]**2)))); ampsq=h0.x**2+h0c.x**2; nz=np.nonzero(ampsq>1e-8*ampsq.max())[0]; Lw=(nz[-1]+1-nz[0])*dt; T_=n*dt-nz[0]*dt; tn=np.exp(-2j*np.pi*d/T_); e2=np.fft.irfft(H*np.exp(.7j)*(R+tn*R*R),n); 
g=lambda e:abs(np.fft.ifft(np.fft.fft(np.where(np.arange(n)>len(h0.x),x,0))*np.conj(np.r_[2*np.fft.rfft(np.where(np.arange(n)>len(h0.x),e,0)),np.zeros(n-n//2-1)]))).max()/np.sqrt(np.sum(x[k]**2)*np.sum(e[k]**2))
print('best overlap with free phase: printed form %.4f, second echo turned by %.0f degrees %.4f | length of the merger wave in the code %.2f s, delay %.2f s'%(g(e),np.degrees(2*np.pi*d/T_),g(e2),Lw,d)); en=lambda y:np.sum(np.gradient(y,dt)**2); after=np.arange(n)>len(h0.x)+200; print('energy of the two echoes at a size of 1.07 in per cent of the merger (test merger, 230 suns, spin 0.65): printed equations %.1f, code %.1f'%(100*1.07**2*en(np.where(after,e,0))/en(h),100*1.07**2*en(np.where(after,x,0))/en(h))); print('RESULT halfcheck')
