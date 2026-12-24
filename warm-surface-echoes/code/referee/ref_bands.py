import sys; sys.argv=['x','none']; exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'ref_echo.py')).read().split("if __name__=='__main__'")[0])
ed=np.array([-99,-6,-3,-1,1,3,6]); tot=np.zeros(6); top={}; f=np.arange(8193)/8.; bd=(f>=20)&(f<=900); ln=[]
for n in EV:
    p=np.load(O+n+'.npz'); a,M=float(p['a']),float(p['Mf']); h=wave(float(p['m1']),float(p['m2']),float(p['chi']),f)*kern(a,M,f,1,flat=True); rp=1+np.sqrt(1-a*a); TH=(rp-1)/(4*np.pi*rp); u=(2*np.pi*f*M*G-a/rp)/TH; q=np.zeros(6); loc=[]
    for d,(x,t0) in strain(n).items():
        if 'C_'+d not in p.files: continue
        m=8*4096; w=hann(m,False); P=[]; near=[]; c0=EV[n]['gps']
        for i in range(0,len(x)-m+1,m//2):
            c=t0+(i+m/2)/4096-c0; s=x[i:i+m]
            if abs(c)<5 or not np.isfinite(s).all() or s.std()==0: continue
            y=np.abs(np.fft.rfft((s-s.mean())*w))[:8193]**2; P.append(y); near.append(abs(c)<26)
        P=np.array(P); near=np.array(near); S=np.median(P,0)/np.log(2)*2/(4096*(w**2).sum()); e=abs(p['C_'+d])**2*abs(h)**2/S*4/8; q+=np.histogram(u[bd],ed,weights=e[bd])[0]; W=np.where(bd,abs(h*kern(a,M,f,1))**2/S,0); W/=W.sum(); loc.append(np.sqrt((W*(P[near].mean(0)/(np.median(P,0)/np.log(2)))).sum())); hum=sum(W[abs(f-k)<1.5].sum() for k in (60,120,180,240,300)); ln.append(hum)
    tot+=q; top[n]=(q,loc)
print('bands of (w-mOmega_H)/T_H',ed.tolist()); print('loudness of a perfectly reflecting surface in each band, 42 events:',np.sqrt(tot).round(1).tolist()); print('GW250114:',np.sqrt(top['GW250114_082203'][0]).round(1).tolist()); print('a band-by-band 90%% limit would be about 5.2/loudness:',(5.2/np.sqrt(tot)).round(3).tolist())
k=sorted(EV,key=lambda n:-top[n][0].sum())[:12]; print('noise scatter within 26 s of the event relative to the 512 s average, echo band, 12 loudest events:',[[round(v,2) for v in top[n][1]] for n in k]); al=np.array([v for n in EV for v in top[n][1]]); print('all: median %.3f, 5-95%% %.2f-%.2f, max %.2f; share of the echo weight within 1.5 Hz of mains lines: median %.4f, max %.4f'%(np.median(al),*np.percentile(al,[5,95]),al.max(),np.median(ln),max(ln)))
print('RESULT bands')
