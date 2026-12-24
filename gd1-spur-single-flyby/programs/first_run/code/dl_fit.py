"""Program 1. modes: controls (never touches the spur box) | open (the number). DR4 motions, mixture spur + background, free own scatter."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from scipy.optimize import minimize; from dl_common import *
KM=4.7405*8.0; W1,W2=1.2,.6; EMAX=.25; rng=np.random.default_rng(85)
def load(which='dr4'):
    import csv; R={}
    for r in csv.DictReader(open(H+'/data/dr4_strip.csv')):
        k=r['dr3_source_id']
        if k not in R or float(r['angular_distance'])<float(R[k]['angular_distance']): R[k]=r
    fl=lambda x: float(x) if x not in('','null') else np.nan
    A={c:np.array([fl(r[c]) for r in R.values()]) for c in 'ra dec parallax parallax_error pmra pmdec pmra_error pmdec_error pmra_pmdec_corr phot_g_mean_mag ruwe'.split()}; ids=np.array(list(R)); p1,p2=sky(A['ra'],A['dec'])
    m1,m2,v1,v2,v12=pm(A['ra'],A['dec'],A['pmra'],A['pmdec'],A['pmra_error'],A['pmdec_error'],A['pmra_pmdec_corr']); T=np.load(H+'/data/track_dr3.npz')
    if which=='dr3':
        D={l.split()[0]:[float(x) for x in l.split()[1:]] for l in open(H+'/data/tpw_strip.txt')}; Z=np.array([D[i] for i in ids]); m1,m2,v1,v2,v12=Z[:,4],Z[:,5],Z[:,6]**2,Z[:,7]**2,0*Z[:,6]; ok=np.isfinite(m1)
    else: ok=np.isfinite(m1)&(A['ruwe']<1.4)
    ok&=np.abs(A['parallax']-.125)<3*A['parallax_error']+.05
    d=p2-np.polyval(T['c'],p1); e=np.sqrt((v1+v2)/2); ok&=e<(EMAX if which=='dr4' else 2*EMAX)
    S=dict(id=ids,p1=p1,d=d,m1=m1,m2=m2,v1=v1,v2=v2,v12=v12,g=A['phot_g_mean_mag'],e=e); S={k:v[ok] for k,v in S.items()}
    # stream track in the motions, DR4: 5th order in phi1, from stars on the stream (|d|<0.4), three rounds, own scatter 0.06; the spur box is not used
    s=(np.abs(S['d'])<.4)&(S['p1']>-60)&(S['p1']<-15); t1,t2=T['t1'],T['t2']
    for w in (.5,.35,.3,.25,.25):
        k=s&(np.abs(S['m1']-np.polyval(t1,S['p1']))<np.hypot(w,2.5*np.sqrt(S['v1'])))&(np.abs(S['m2']-np.polyval(t2,S['p1']))<np.hypot(w,2.5*np.sqrt(S['v2'])))
        t1=np.polyfit(S['p1'][k]+37,S['m1'][k],5,w=1/np.sqrt(S['v1'][k]+.06**2)); t2=np.polyfit(S['p1'][k]+37,S['m2'][k],5,w=1/np.sqrt(S['v2'][k]+.06**2)); f=lambda t,x:np.polyval(t,x+37)
        t1=np.polyfit(np.linspace(-60,-15,400),f(t1,np.linspace(-60,-15,400)),5); t2=np.polyfit(np.linspace(-60,-15,400),f(t2,np.linspace(-60,-15,400)),5)
    S['D1']=S['m1']-np.polyval(t1,S['p1']); S['D2']=S['m2']-np.polyval(t2,S['p1']); S['w']=(np.abs(S['D1'])<W1)&(np.abs(S['D2'])<W2); return S
def inbox(S,shift=0.,lo=BOX[0],hi=BOX[1]): return (S['p1']>lo)&(S['p1']<hi)&(np.abs(S['d']-np.interp(S['p1'],SX,SY)-shift)<BOX[2])
def bgmodel(S):
    """background density in the (D1,D2) window: exp of a quadratic, from stars 1.9 to 4.2 deg off the stream, -44<phi1<-19"""
    k=S['w']&(np.abs(S['d'])>1.9)&(S['p1']>-44)&(S['p1']<-19); x,y=S['D1'][k]/W1,S['D2'][k]/W2; u=np.linspace(-.975,.975,40); X,Y=np.meshgrid(u,u)
    q=lambda a,x,y: a[0]*x+a[1]*y+a[2]*x*x+a[3]*x*y+a[4]*y*y; L=lambda a: -(q(a,x,y).sum()-len(x)*np.log(np.exp(q(a,X,Y)).mean()*4)); a=minimize(L,np.zeros(5)).x
    n=np.log(np.exp(q(a,X,Y)).mean()*4); return (lambda D1,D2: np.exp(q(a,D1/W1,D2/W2)-n)/W1/W2),k.sum()
def nll(par,s,bg,tem=None):
    a1,a2,ls1,ls2,lf=par; f=1/(1+np.exp(-lf)); s1,s2=np.exp(ls1),np.exp(ls2)
    if tem is None: m1,m2=a1,a2
    else: m1,m2=a1*tem[0],a2*tem[1]
    A,B,C=s['v1']+s1**2,s['v2']+s2**2,s['v12']; det=A*B-C*C; x,y=s['D1']-m1,s['D2']-m2; g=np.exp(-.5*(B*x*x-2*C*x*y+A*y*y)/det)/2/np.pi/np.sqrt(det)
    pr=.5*((ls1-np.log(.08))/.7)**2+.5*((ls2-np.log(.06))/.7)**2   # own scatter: 0.08 and 0.06 mas/yr within a factor 2 (1 sigma)
    return -np.log(f*g+(1-f)*bg).sum()+pr
def fit(s,bgf,tem=None,fix=None):
    bg=bgf(s['D1'],s['D2']); best=None
    for a0 in ((0,0),(.3,.08),(-.2,0)) if tem is None else ((1,1),(0,0),(.5,.5)):
        for lf in (0.,1.):
            if fix is None: r=minimize(nll,[*a0,np.log(.08),np.log(.06),lf],args=(s,bg,tem),method='Nelder-Mead',options=dict(maxiter=4000,maxfev=4000,xatol=1e-4,fatol=1e-4))
            else: r=minimize(lambda z:nll([*fix,*z],s,bg,tem),[np.log(.08),np.log(.06),lf],method='Nelder-Mead',options=dict(maxiter=2000,xatol=1e-4,fatol=1e-4))
            if best is None or r.fun<best.fun: best=r
    return best
def err(s,bgf,b,i,tem=None):
    bg=bgf(s['D1'],s['D2']); out=[]
    for sg in(-1,1):
        st=.004 if tem is None else .02; x=b.x.copy(); k=0; prev=0
        while k<200:
            k+=1; val=b.x[i]+sg*k*st; z=[j for j in range(5) if j!=i]; g=lambda y:nll(np.insert(y,i,val),s,bg,tem); r=minimize(g,x[z],method='Nelder-Mead',options=dict(maxiter=600,xatol=1e-3,fatol=1e-3)); x=np.insert(r.x,i,val); dl=r.fun-b.fun
            if dl>=.5: out.append(st*(k-1+(.5-prev)/(dl-prev))); break
            prev=dl
        else: out.append(np.nan)
    return np.nanmean(out)
sub=lambda S,k:{a:v[k] for a,v in S.items()}
def report(S,k,bgf,t):
    s=sub(S,k&S['w']); b=fit(s,bgf); f=1/(1+np.exp(-b.x[4])); e1,e2=err(s,bgf,b,0),err(s,bgf,b,1); print('%-26s n=%3d stream stars %.1f  d_mu1 %+.3f +- %.3f  d_mu2 %+.3f +- %.3f mas/yr  scatter %.3f %.3f'%(t,len(s['D1']),f*len(s['D1']),b.x[0],e1,b.x[1],e2,np.exp(b.x[2]),np.exp(b.x[3])),flush=True); return b,e1,e2,s
def main(mode):
    S=load(); bgf,nb=bgmodel(S); print('DR4 sample',len(S['p1']),'background stars',nb)
    if mode=='controls':
        on=(np.abs(S['d'])<.35); 
        for lo,hi in((-60,-54),(-54,-48),(-27,-21),(-21,-15)): report(S,on&(S['p1']>lo)&(S['p1']<hi),bgf,f'on stream {lo}..{hi}')
        # 27 stream-like stars + background of the size of the spur box, drawn from on-stream windows far from the gap
        far=np.where(on&S['w']&((S['p1']<-50)|(S['p1']>-25)))[0]; Z=[]
        sh=[x for x in(-3.2,-2.5,2.6) ]; 
        for i in range(60):
            b=np.where(inbox(S,sh[i%3])&S['w'])[0]; k=np.r_[rng.choice(far,30,replace=False),b]; s=sub(S,k); r=fit(s,bgf); Z.append([r.x[0],r.x[1],err(s,bgf,r,0),err(s,bgf,r,1)])
        Z=np.array(Z); print('real stream stars moved into real background: mean %.4f %.4f rms %.4f %.4f claimed err %.4f %.4f'%(*Z[:,:2].mean(0),*Z[:,:2].std(0),*np.nanmedian(Z[:,2:],0)))
        # injection of the printed models
        for n in ('zero','A','B','C'):
            tf=None if n=='zero' else template(n)[0]; O=[]
            for i in range(24):
                b=np.where(inbox(S,sh[i%3])&S['w'])[0]; j=rng.choice(far,30,replace=False); s=sub(S,np.r_[j,b]); x=rng.uniform(-36,-27,30); s['p1']=np.r_[x,S['p1'][b]]
                if tf: a,c=tf(x); s['D1'][:30]+=a; s['D2'][:30]+=c
                ms=[]; 
                for m in 'ABC': tm=template(m)[0](s['p1']); r=fit(s,bgf,tm); r1=fit(s,bgf,tm,(1,1)); r0=fit(s,bgf,tm,(0,0)); ms+= [r.x[0],r1.fun-r0.fun]
                O.append(ms)
            O=np.array(O); print('injected',n,'| amplitude A,B,C mean',O[:,[0,2,4]].mean(0).round(2),'rms',O[:,[0,2,4]].std(0).round(2),'| lnL(no kick)-lnL(printed) median',np.median(O[:,[1,3,5]],0).round(1),'worst',(O[:,[1,3,5]].max(0) if n!='zero' else O[:,[1,3,5]].min(0)).round(1),flush=True)
    if mode=='open':
        for w in('dr4','dr3'):
            S=load(w); bgf,nb=bgmodel(S); print('==',w,len(S['p1'])); k=inbox(S); b,e1,e2,s=report(S,k,bgf,'SPUR'); b0=fit(s,bgf,None,(0,0)); print('lnL(best offset)-lnL(no offset) %.2f'%(b0.fun-b.fun))
            for m in 'ABC':
                tm=template(m)[0](s['p1']); r=fit(s,bgf,tm); r1=fit(s,bgf,tm,(1,1)); r0=fit(s,bgf,tm,(0,0)); print('printed',m,'amplitude mu1 %.3f +- %.3f mu2 %.2f; lnL(A=0)-lnL(A=1) = %+.1f; best-A1 %.1f'%(r.x[0],err(s,bgf,r,0,tm),r.x[1],r1.fun-r0.fun,r1.fun-r.fun))
            if w=='dr4':
                for a,c in((-36,-33),(-33,-30),(-30,-27)): report(S,inbox(S,0,a,c),bgf,f'spur {a}..{c}')
                bg=bgf(s['D1'],s['D2']); f=1/(1+np.exp(-b.x[4])); A,B=s['v1']+np.exp(2*b.x[2]),s['v2']+np.exp(2*b.x[3]); g=np.exp(-.5*((s['D1']-b.x[0])**2/A+(s['D2']-b.x[1])**2/B))/2/np.pi/np.sqrt(A*B); pr=f*g/(f*g+(1-f)*bg); np.savetxt(H+'/data/spur_stars_dr4.txt',np.c_[s['id'],s['p1'].round(3),s['d'].round(3),s['g'].round(2),s['D1'].round(4),s['D2'].round(4),np.sqrt(s['v1']).round(4),np.sqrt(s['v2']).round(4),pr.round(3)],fmt='%s')
    print('RESULT mode',mode,'done')
if __name__=='__main__': main(sys.argv[1])
