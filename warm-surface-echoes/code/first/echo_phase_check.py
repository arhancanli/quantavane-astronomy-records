"""Two small checks for GW250114: what the barrier factor changes in the loudness of a full echo, and how far the phase factor of equation (1) moves the middle of the echo. python echo_phase_check.py"""
import os,numpy as np
from importlib import util
_p=os.path.join(os.path.dirname(os.path.abspath(__file__)),'echo_map.py'); _s=util.spec_from_file_location('echo_map',_p); M=util.module_from_spec(_s); _s.loader.exec_module(M)
P=M.post('GW250114_082203'); mf,af=np.median(P['M']),np.median(P['a']); f=np.arange(8*M.FS//2+1)/8.; h=M.wave(P['m1'],P['m2'],P['chi'],f); D=M.strain('GW250114_082203'); x,t0=D['H1']; n4=16384; ha=np.hanning(n4); Q=np.median([abs(np.fft.rfft(x[i:i+n4]*ha))**2 for i in range(0,200*4096,n4//2)],0); Sx=np.interp(f,np.arange(n4//2+1)/4.,Q); b=(f>=20)&(f<=900)
k0=M.kernel('int+',af,mf,f); w=2*np.pi*f*mf*M.MT; q=np.sqrt(1-af*af); rp=1+q; TH=q/rp/4/np.pi; nb=np.exp(-abs(w-af/rp)/2/TH); r=lambda K:np.sqrt(np.sum((abs(h*K)**2/Sx)[b])); print('full echo without the barrier factor / with it: %.4f'%(r(nb)/r(k0)))
def mid(K): u=np.where(b,h*K/np.sqrt(Sx),0)*np.exp(-1j*np.pi*f*8); e=abs(np.fft.ifft(np.r_[u,np.zeros(8*M.FS-len(u))]))**2; t=np.arange(8*M.FS)/M.FS-4; j=abs(t-t[e.argmax()])<.06; return 1e3*(t[j]*e[j]).sum()/e[j].sum(),1e3*t[e.argmax()]
z=mid(np.abs(k0)); print('middle of the echo relative to no phase factor, ms (mean, peak): sign + %.1f %.1f, sign - %.1f %.1f'%(mid(k0)[0]-z[0],mid(k0)[1]-z[1],mid(M.kernel('int-',af,mf,f))[0]-z[0],mid(M.kernel('int-',af,mf,f))[1]-z[1]))
print('RESULT phase check')
