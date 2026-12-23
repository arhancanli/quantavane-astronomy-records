"""sign test of the node from velocities. args: codedir  control|star ID"""
import sys,json; sys.path.insert(0,sys.argv[1]); from ck2_lib import *; from ck2_orb import kep
T=sample(); RV=json.load(open(D+'rv.json')); ix={i:j for j,i in enumerate(T['id'])}; R=np.radians; rng=np.random.default_rng(4)
def tem(t,P,e,a,inc,w,T0,plx):
    E=kep(2*np.pi*(t-T0)/P,e); nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return 29.7847*a/plx*np.sin(R(inc))/(P/365.25)/np.sqrt(1-e*e)*(np.cos(nu+R(w))+e*np.cos(R(w)))
def draws(j,n):
    out=[]
    for k in range(n):
        o=[]
        for c in 'oi':
            ep=lambda q: T[q+c][j]+(rng.normal()*T['e'+q+c][j] if k and T['e'+q+c][j]<1e3 else 0)
            e=np.clip(ep('e'),0,.95); P=T['P'+c][j]+(rng.normal()*T['eP'+c][j] if k else 0); 
            dw=rng.normal()*np.degrees(T['ea'+c][j]/T['a'+c][j])*1.4 if k else 0   # phase error from the signal to noise
            o.append((P,e,T['a'+c][j],np.clip(ep('i'),1,179),T['w'+c][j]+dw,T['T'+c][j],T['plx'][j]))
        out.append(o)
    return out
def clean(v): v=np.array([x for x in v if x[1] is not None and x[2] is not None and np.isfinite(x[1]) and np.isfinite(x[2]) and x[2]>0],float); return v
def test(t,y,s,dr,jit=None):
    """free factors on the best orbit; D averaged over draws. extra scatter chosen so that the free fit has chi2/dof 1"""
    To,Ti=[tem(t,*o) for o in dr[0]]; A=np.array([np.ones(len(t)),To,Ti]).T
    def fr(sj): W=1/np.hypot(s,sj); x=np.linalg.lstsq(A*W[:,None],y*W,rcond=None)[0]; r=(y-A@x)*W; return x,W,r
    k=np.ones(len(t),bool); sj=0.
    for _ in range(4):
        x,W,r=fr(sj)
        lo,hi=0,60.
        for _ in range(30):
            sj=(lo+hi)/2; x,W,r=fr(sj); lo,hi=(sj,hi) if (r**2).sum()>len(t)-3 else (lo,sj)
        g=abs(r)<4
        if g.all(): break
        t,y,s,A=t[g],y[g],s[g],A[g]
    C=np.linalg.inv((A*W[:,None]).T@(A*W[:,None])); E=[]
    def c2(m): d=y-m; g=(d*W*W).sum()/(W*W).sum(); return (((d-g)*W)**2).sum()
    for o in dr:
        a,b=[tem(t,*q) for q in o]; E.append([c2(p*a+q*b) for p,q in((1,1),(-1,-1),(1,-1),(-1,1))])
    E=np.array(E); L=-2*np.log(np.mean(np.exp(-.5*(E-E.min())),0)+1e-300); D=min(L[0],L[1])-min(L[2],L[3]); return x[1],x[2],C[1,1]**.5,C[2,2]**.5,D,sj,len(t)
if __name__=='__main__':
    if sys.argv[2]=='control':
        S1={r['source_id']:r for r in csv.DictReader(open(D+'mo.csv')) if r['solution_type']=='SB1SB1'}; n=0; tot=[]; agree=[]
        for i in RV:
            if i=='5631957531114701056' or i not in ix: continue
            j=ix[i]; v=clean(RV[i])
            if len(v)<20 or T['ai'][j]<8*T['eai'][j]: continue
            dr=draws(j,40); a,b,sa,sb,Dd,sj,m=test(v[:,0]-2739.375,v[:,1],v[:,2],dr)
            sp=''
            if i in S1:   # independent velocity orbits of Gaia: omega of the primary, receding convention; listed omega of positions must equal it or differ by 180
                r=S1[i]; w={}
                for c in('','2'):
                    for q in 'oi':
                        if abs(f(r['period'+c])/T['P'+q][j]-1)<.1: w[q]=np.cos(R(f(r['arg_periastron'+c])-T['w'+q][j]))
                if len(w)==2 and T['ei'][j]>2*T['eei'][j] and T['eo'][j]>2*T['eeo'][j]: sp='same' if w['o']*w['i']>0 else 'opposite'
            if abs(b)<8*sb or abs(a)<5*sa: continue
            true=np.sign(a*b); n+=1; ok=[]; dd=[]
            if sp: agree.append((sp=='same')==(true>0))
            for _ in range(40):
                g=rng.choice(len(v),min(62,len(v)),replace=False); q=v[g].copy(); amp=np.std(tem(q[:,0]-2739.375,*dr[0][1])); need=.36*amp*np.sqrt(len(g)); s=np.sqrt(np.maximum(need**2-np.median(q[:,2])**2,0)); q[:,1]+=rng.normal(0,s,len(g)); q[:,2]=np.hypot(q[:,2],s)
                z=test(q[:,0]-2739.375,q[:,1],q[:,2],dr[:25]); d_=z[4]*(-1)*true; ok.append(d_>0); dd.append(d_)
            tot+=dd; print(i,'n',m,'Ao %.2f+-%.2f Ai %.2f+-%.2f D %.0f extra %.1f'%(a,sa,b,sb,Dd,sj),'|',sp,'| spoiled: right %.2f median |D| right way %.1f'%(np.mean(ok),np.median(dd)),flush=True)
        t=np.array(tot); print('RESULT controls',n,'full-data sign equals Gaia velocity solution',sum(agree),'of',len(agree),'; spoiled right %.3f'%np.mean(t>0)); 
        for lo,hi in((0,4),(4,9),(9,16),(16,99)): m=(abs(t)>=lo)&(abs(t)<hi); print('  |D| %d-%d: n %d right %.3f'%(lo,hi,m.sum(),np.mean(t[m]>0) if m.sum() else np.nan))
    else:
        i=sys.argv[3]; j=ix[i]; v=clean(RV[i]); 
        for lab,sel in(('all',slice(None)),('first half',slice(0,len(v)//2)),('second half',slice(len(v)//2,None))): z=test((v[:,0]-2739.375)[sel],v[sel,1],v[sel,2],draws(j,400)); print(i,lab,'n %d Ao %.2f+-%.2f Ai %.2f+-%.2f D %.1f extra scatter %.1f'%(z[6],z[0],z[2],z[1],z[3],z[4],z[5]))
        J=[]
        for k in range(len(v)): z=test(np.delete(v[:,0]-2739.375,k),np.delete(v[:,1],k),np.delete(v[:,2],k),draws(j,60)); J.append((z[1],z[4]))
        J=np.array(J); print('leave one visit out: Ai %.2f to %.2f, D %.1f to %.1f'%(J[:,0].min(),J[:,0].max(),J[:,1].min(),J[:,1].max()))
