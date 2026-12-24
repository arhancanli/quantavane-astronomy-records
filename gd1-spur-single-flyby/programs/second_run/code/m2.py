"""RULE2, parts 1 and 2: motion of the clean spur against the stream, NO cut on motion, whole motion plane; then read as a distance. m2.py controls | open"""
import sys,os,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,csv; from scipy.optimize import minimize; from dl_common import *
CL=(.62,1.85,-36.,-26.5); SYS=.015; T0=np.load(H+'/data/track_dr3.npz')
def read(f):
    R={}
    for r in csv.DictReader(open(H+'/data/'+f)):
        k=r['dr3_source_id']
        if r['pmra'] not in('','null') and (k not in R or float(r['angular_distance'])<float(R[k]['angular_distance'])): R[k]=r
    fl=lambda x: float(x) if x not in('','null') else np.nan; g=lambda c: np.array([fl(r[c]) for r in R.values()]); p1,p2=sky(g('ra'),g('dec')); m1,m2,v1,v2,v12=pm(g('ra'),g('dec'),g('pmra'),g('pmdec'),g('pmra_error'),g('pmdec_error'),g('pmra_pmdec_corr'))
    S=dict(id=np.array(list(R)),ra=g('ra'),dec=g('dec'),p1=p1,d=p2-np.polyval(T0['c'],p1),m1=m1,m2=m2,v1=v1,v2=v2,v12=v12,g=g('phot_g_mean_mag'),e=np.sqrt((v1+v2)/2)); ok=(g('ruwe')<1.4)&(np.abs(g('parallax')-.125)<3*g('parallax_error')+.05)&(S['e']<.25); return {k:v[ok] for k,v in S.items()}
sub=lambda S,k:{a:v[k] for a,v in S.items()}
def ref(S):   # stream track in motion: 5th order polynomials from stars within 0.35 deg of the stream, sigma clipping on the motion of the stream itself
    x=S['p1']+37; s=(np.abs(S['d'])<.35)&(S['p1']>-60)&(S['p1']<-15); f1=np.polyval(T0['t1'],S['p1']); f2=np.polyval(T0['t2'],S['p1'])
    for w in(.5,.35,.3,.25,.25): k=s&(np.abs(S['m1']-f1)<np.hypot(w,2.5*np.sqrt(S['v1'])))&(np.abs(S['m2']-f2)<np.hypot(.7*w,2.5*np.sqrt(S['v2']))); a=np.polyfit(x[k],S['m1'][k],5,w=1/np.sqrt(S['v1'][k]+.08**2)); b=np.polyfit(x[k],S['m2'][k],5,w=1/np.sqrt(S['v2'][k]+.03**2)); f1,f2=np.polyval(a,x),np.polyval(b,x)
    return a,b,k.sum()
def off(S,a,b): S['D1']=S['m1']-np.polyval(a,S['p1']+37); S['D2']=S['m2']-np.polyval(b,S['p1']+37); return S
def bgpdf(B,h=.3):   # background: gaussian smoothing of all off-stream stars in the whole plane
    X,Y=B['D1'],B['D2']; return lambda x,y: np.array([(np.exp(-.5*((X-u)**2+(Y-v)**2)/h**2)).sum() for u,v in zip(x,y)])/len(X)/2/np.pi/h**2
def nll(q,s,bg,tem):
    a,b,l1,l2,lf=q; f=1/(1+np.exp(-lf)); m1,m2=(a,b) if tem is None else (a*tem[0],a*tem[1]); A,B,C=s['v1']+np.exp(2*l1),s['v2']+np.exp(2*l2),s['v12']; D=A*B-C*C; x,y=s['D1']-m1,s['D2']-m2
    return -np.log(f*np.exp(-.5*(B*x*x-2*C*x*y+A*y*y)/D)/2/np.pi/np.sqrt(D)+(1-f)*bg+1e-300).sum()+.5*((l1-np.log(.08))/.7)**2+.5*((l2-np.log(.04))/.7)**2+(.5*b*b if tem is not None else 0)
def fit(s,bg,tem=None,starts=((0,0),(.45,.1),(-.3,0),(0,.3),(0,-.3),(1,.3)),fix=None):
    best=None
    for a0 in starts:
        x0=[*a0,np.log(.08),np.log(.04),-2.]
        g=(lambda z:nll(z,s,bg,tem)) if fix is None else (lambda z:nll([*fix,*z],s,bg,tem)); r=minimize(g,x0 if fix is None else x0[2:],method='Nelder-Mead',options=dict(maxiter=6000,maxfev=6000,xatol=1e-4,fatol=1e-4))
        if best is None or r.fun<best.fun-1e-6: best=r
    return best
def perr(s,bg,b,i,tem=None):
    o=[]
    for sg in(-1,1):
        x=b.x.copy(); p=0.; st=.003
        for k in range(1,150):
            z=[j for j in range(5) if j!=i]; v=b.x[i]+sg*k*st; r=minimize(lambda y:nll(np.insert(y,i,v),s,bg,tem),x[z],method='Nelder-Mead',options=dict(maxiter=500,xatol=1e-3,fatol=1e-3)); x=np.insert(r.x,i,v); d=r.fun-b.fun
            if d>=.5: o.append(st*(k-1+(.5-p)/max(d-p,1e-9))); break
            p=d
    return np.mean(o) if o else np.nan
def show(s,bgf,t,tem=None):
    bg=bgf(s['D1'],s['D2']); b=fit(s,bg,tem); f=1/(1+np.exp(-b.x[4])); e=[perr(s,bg,b,0,tem),perr(s,bg,b,1,tem) if tem is None else 0]; print('%-30s stars %4d of them with one motion %.1f | along %+.3f +- %.3f across %+.3f +- %.3f | own scatter %.3f %.3f'%(t,len(bg),f*len(bg),b.x[0],e[0],b.x[1],e[1],np.exp(b.x[2]),np.exp(b.x[3])),flush=True); return b,e,bg
def curve(n):   # printed Fig. 4 of 2019: only the branch from the edge of the gap to the end of the spur, in the order of the stars; nothing beyond
    P=json.load(open(H+'/data/bonaca2019_fig4_points.json')); cx={'A':67,'B':219,'C':371}[n]; x0={'A':66.7,'B':218.62796,'C':370.55592}[n]; a,b=np.array(P[f'{cx}_194']),np.array(P[f'{cx}_50']); x=(a[:,0]-x0-24.22368)/4.844736-50; y=(a[:,1]-263.017079)/98.8074; z=(b[:,1]-106.128628)/341.99889
    if x[0]<x[-1]: x,y,z=x[::-1],y[::-1],z[::-1]
    e=1
    while x[e]<x[e-1]+1e-6: e+=1          # down the stream to the edge of the gap, where the line turns back
    j=e=e-1
    while j+1<len(x) and x[j+1]>x[j]-1e-6: j+=1
    return x[e:j+1],y[e:j+1],z[e:j+1]
def data():
    A=read('dr4_strip.csv'); a,b,n=ref(A); A=off(A,a,b); B=off(read('dr4_box2.csv'),a,b); print('stream track from',n,'stars; colour-selected stars without cut on motion',len(B['p1'])); return A,B,a,b
box=lambda S,l=CL[0],h=CL[1],x=CL[2],y=CL[3]: (S['d']>l)&(S['d']<h)&(S['p1']>x)&(S['p1']<y)
if __name__=='__main__':
    for n in 'ABC': x,y,z=curve(n); print('printed',n,'from %.1f to %.1f'%(x[0],x[-1]),'at -34,-33,-32,-31.2:',np.interp([-34,-33,-32,-31.2],x,y,right=np.nan).round(3),np.interp([-34,-33,-32,-31.2],x,z,right=np.nan).round(3))
    A,B,a,b=data(); far=(np.abs(B['d'])>1.9)&(np.abs(B['d'])<4.2); bgf=bgpdf(sub(B,far)); rng=np.random.default_rng(24); print('off-stream stars',far.sum())
    if sys.argv[1]=='controls':
        on=np.where((np.abs(A['d'])<.35)&((A['p1']<-48)|(A['p1']>-25))&(np.abs(A['D1'])<np.hypot(.3,3*np.sqrt(A['v1'])))&(np.abs(A['D2'])<np.hypot(.15,3*np.sqrt(A['v2']))))[0]; low=np.where((B['d']<-1.9)&(B['d']>-3.13)&(B['p1']>-36)&(B['p1']<-26.5))[0]; print('mirror piece of sky, far below the stream:',len(low),'stars')
        for n in('none','A','B','C'):
            O=[]
            for i in range(30):
                j=rng.choice(on,50,replace=False); s={k:np.r_[A[k][j],B[k][low]] for k in B}; 
                if n!='none': x,y,z=curve(n); u=rng.uniform(max(x[0],-36),x[-1],50); s['p1'][:50]=u; s['D1'][:50]+=np.interp(u,x,y); s['D2'][:50]+=np.interp(u,x,z)
                bg=bgf(s['D1'],s['D2']); r=fit(s,bg,starts=((0,0),(.45,.1),(0,.3))); O.append([r.x[0],r.x[1],50/(len(bg)/(1+np.exp(-r.x[4])))])
            O=np.array(O); print('50 real stream stars, kick',n,': found along %+.3f across %+.3f scatter %.3f %.3f, true/found number %.2f'%(*O[:,:2].mean(0),*O[:,:2].std(0),np.median(O[:,2])),flush=True)
        for lo_,hi_ in((-60,-54),(-54,-48),(-25,-20),(-20,-15)): w=lambda S:(np.abs(S['D1'])<1.2)&(np.abs(S['D2'])<.7); s=sub(A,w(A)&(np.abs(A['d'])<.35)&(A['p1']>lo_)&(A['p1']<hi_)); fr=w(B)[far].mean(); show(s,lambda x,y:bgf(x,y)/fr,'on the stream %d..%d'%(lo_,hi_))
    else:
        s=sub(B,box(B)); 
        c=[(x,y,((np.abs(s['D1']-x)<.125)&(np.abs(s['D2']-y)<.125)).sum(),far.sum()) for x in np.arange(-4,8,.25) for y in np.arange(-3,5,.25)]; nb=lambda x,y:((np.abs(B['D1'][far]-x)<.375)&(np.abs(B['D2'][far]-y)<.375)).sum()/9*(((np.abs(s['D1'])>1.5)|(np.abs(s['D2'])>1.)).sum()/((np.abs(B['D1'][far])>1.5)|(np.abs(B['D2'][far])>1.)).sum()); c.sort(key=lambda z:-(z[2]-nb(z[0],z[1]))/np.sqrt(z[2]+1)); print('strongest cells of the whole plane (along, across, stars, expected):',[(x,y,int(n),round(nb(x,y),2)) for x,y,n,_ in c[:4]])
        b0,e,bg=show(s,bgf,'CLEAN SPUR 0.62..1.85 deg'); r0=fit(s,bg,fix=(0,0)); print('   lnL lost at zero %.2f'%(r0.fun-b0.fun),' total error along %.3f across %.3f'%tuple(np.hypot(e,SYS)))
        P=[]; 
        for x,y in((-36,-33),(-33,-30),(-30,-26.5)): u=show(sub(B,box(B,x=x,y=y)),bgf,'  phi1 %.1f..%.1f'%(x,y)); P.append([u[0].x[0],u[1][0],u[0].x[1],u[1][1]])
        for t,k in(('  G<19.3',B['g']<19.3),('  G>=19.3',B['g']>=19.3),('  0.62..1.1 deg',B['d']<1.1),('  1.1..1.85 deg',B['d']>=1.1)): show(sub(B,box(B)&k),bgf,t)
        for n in 'ABC':
            x,y,z=curve(n); q=sub(s,(s['p1']>x[0])&(s['p1']<x[-1])); tem=(np.interp(q['p1'],x,y),np.interp(q['p1'],x,z)); u=show(q,bgf,'  size of the printed kick %s'%n,tem); r0=fit(q,u[2],tem,fix=(0,0)); r1=fit(q,u[2],tem,fix=(1,0)); print('   mean printed offset %.2f; lnL(none)-lnL(printed) %.1f'%(tem[0].mean(),r1.fun-r0.fun))
        f=1/(1+np.exp(-b0.x[4])); V1,V2=s['v1']+np.exp(2*b0.x[2]),s['v2']+np.exp(2*b0.x[3]); g=np.exp(-.5*((s['D1']-b0.x[0])**2/V1+(s['D2']-b0.x[1])**2/V2))/2/np.pi/np.sqrt(V1*V2); pr=f*g/(f*g+(1-f)*bg); k=pr>.05; o=np.argsort(s['p1'][k])
        with open(H+'/data/spur_table.csv','w') as F: F.write('gaia_dr3_source_id,ra,dec,phi1,height_deg,G,along,across,along_err,across_err,probability\n'); [F.write('%s,%.6f,%.6f,%.3f,%.3f,%.2f,%.4f,%.4f,%.4f,%.4f,%.3f\n'%(s['id'][k][i],s['ra'][k][i],s['dec'][k][i],s['p1'][k][i],s['d'][k][i],s['g'][k][i],s['D1'][k][i],s['D2'][k][i],s['v1'][k][i]**.5,s['v2'][k][i]**.5,pr[k][i])) for i in o]
        print('probable spur stars (P>0.5):',(pr>.5).sum()); lr=[]   # local reference without any polynomial
        for i in np.where(pr>.5)[0]:
            j=(np.abs(A['d'])<.3)&(np.abs(A['p1']-s['p1'][i])<1.5)&(np.abs(A['D1'])<.35)&(np.abs(A['D2'])<.2); w=1/(A['v1'][j]+.08**2),1/(A['v2'][j]+.03**2); x=A['p1'][j]-s['p1'][i]; lr.append([s['D1'][i]-(w[0]*A['D1'][j]).sum()/w[0].sum(),s['D2'][i]-(w[1]*A['D2'][j]).sum()/w[1].sum(),1/(s['v1'][i]+.08**2),1/(s['v2'][i]+.03**2)])
        lr=np.array(lr); print('against the stream stars within 1.5 deg, no polynomial: along %+.3f +- %.3f across %+.3f +- %.3f'%((lr[:,0]*lr[:,2]).sum()/lr[:,2].sum(),lr[:,2].sum()**-.5,(lr[:,1]*lr[:,3]).sum()/lr[:,3].sum(),lr[:,3].sum()**-.5))
        np.savez(H+'/data/m2_result.npz',along=b0.x[0],along_e=e[0],across=b0.x[1],across_e=e[1],pieces=np.array(P))
    print('RESULT m2',sys.argv[1],'done')
