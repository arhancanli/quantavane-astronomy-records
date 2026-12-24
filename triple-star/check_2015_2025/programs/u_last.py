exec(open('e_blind.py').read().split("if __name__=='__main__'")[0]); import json
t,y,w=prepv('star'); s=np.sin(2*np.pi*(t-TI)/PI)
def z(P,Tm,k=None):
    q=(P/P0)**(1/3); H=H0*q; k=np.ones(len(t),bool) if k is None else k; c=4103.644-H*np.sin(2*np.pi*(4103.644-TI)/PI)*(-1) # track time of the 2026 dip
    u=(t+H*s-c+P/2)%P-P/2; m=-D0*np.clip(1-np.abs(u)/(W0*q),0,1); D=(m*m*w)[k].sum(); return (m*y*w)[k].sum()/D**.5,(m*y*w)[k].sum()/D,int(((m<-.003)&k).sum())
nt=np.abs(t-3094.7)>.6; R=[(1008.994/m,*z(1008.994/m,0),*z(1008.994/m,0,nt)[:2]) for m in range(3,51)]; R.sort(key=lambda r:-r[4])
print('periods 1009/m, m=3..50, clock of the 2026 TESS dip, TESS night 2023 left out in the last two numbers (sigma, size):'); 
for r in R[:4]: print('   P %.2f: %.1f sigma size %.2f visits %d | without 2023: %.1f sigma, size %.2f'%r)
for p in(504.5,336.3,201.8,168.2,91.7,30.6): m=round(1008.994/p); a=z(1008.994/m,0); print('   printed alias %.1f: %.1f sigma, size %.2f, visits %d'%(p,*a))
E=json.load(open(os.path.expanduser('HUNTS/triples2/data/epoch_EpochPhotometry_421.json'))); g=np.array([e['g_obs_time'] for e in E],float)-1802.5; f=np.array([e['g_flux'] for e in E],float); mm,_=model_mean(g); o=ordinary(g); q=(np.abs(inph(g))>.12)&np.isfinite(f); v=f/np.median(f[q])-1; print('Gaia visits',len(g),'deepest predicted extra dip %.4f'%mm.min(),'at',round(g[mm.argmin()],3),'measured %.4f'%v[mm.argmin()],'scatter outside %.4f lowest outside %.4f'%(1.4826*np.median(np.abs(v[q])),v[q].min()),'nearest passage in time (d): %.2f'%min(abs((g-4103.466+P0/2)%P0-P0/2)))
