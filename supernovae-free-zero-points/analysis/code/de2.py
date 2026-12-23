"""Program 2 of lane darkenergy, written apart from de1.py (nothing imported from it): Simpson distances, exact neutrino integral, published sound horizon formulae,
a grid over w0 and wa with a Laplace integral over the other parameters, zero points of the telescopes as explicit parameters, no compression of the supernovae."""
import numpy as np,sys,csv,os
D=os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))),'data','gh','')
CL=299792.458; T=2.7255; OG=2.4728e-5*(T/2.7255)**4; TNU=T*(4/11)**(1/3)*(3.044/3)**.25*8.617333262e-5
# neutrinos: three kinds at TNU (total 3.044), one of 0.06 eV
_q=np.linspace(1e-4,30,3000); _f=_q**2/(np.exp(_q)+1); _n=np.trapezoid(_q*_f,_q)
_la=np.linspace(-9,0,400); _rho=np.array([np.trapezoid(np.sqrt(_q**2+(.06/TNU*np.exp(a))**2)*_f,_q)/_n for a in _la])
ONE=OG*7/8*(4/11)**(4/3)*3.044/3
rnu=lambda a: ONE*a**-4*(2+np.interp(np.log(a),_la,_rho))
def h2E(a,obc,h,w0,wa):
    de=h*h-obc-OG-rnu(1.0); return obc/a**3+OG/a**4+rnu(a)+de*np.exp(-3*(1+w0+wa)*np.log(a)-3*wa*(1-a))
Lg=np.linspace(0,np.log(3.6),3001); A0=np.exp(-Lg); Lh=np.linspace(np.log(3.6),np.log(1100.),801)
def cum(y,x):  # cumulative Simpson on an even grid, linear completion of odd points by local parabola
    h=x[1]-x[0]; o=np.zeros_like(y); o[2::2]=np.cumsum(h/3*(y[:-2:2]+4*y[1:-1:2]+y[2::2])); o[1::2]=o[:-1:2]+h/12*(5*y[:-1:2]+8*y[1::2]-y[2::2]); return o
def zst(ob,om): g1=.0783*ob**-.238/(1+39.5*ob**.763); g2=.56/(1+21.1*ob**1.81); return 1048*(1+.00124*ob**-.738)*(1+g1*om**g2)
_s=np.linspace(0,1,2001)
def rs(ob,obc,z):   # sound horizon to z, Simpson in a^(1/2)
    a=(1/(1+z))*_s[1:]**2; R=3*ob/(4*OG)*a; y=CL/100/np.sqrt(3*(1+R))/(a*a*np.sqrt(obc/a**3+OG/a**4+rnu(a)))*2*_s[1:]/(1+z); y=np.concatenate([[y[0]],y]); return cum(y,_s)[-1]
def model(ob,obc,H0,w0,wa):
    h=H0/100; y=CL/100/np.sqrt(h2E(A0,obc,h,w0,wa))/A0; d=cum(y,Lg); a=np.exp(-Lh); e=CL/100/np.sqrt(h2E(a,obc,h,w0,wa))/a; e2=cum(e,Lh); return d,y*A0,(e2,d[-1])
def theta(ob,obc,m): z=zst(ob,obc)*KZ; e2,d0=m[2]; return 100*rs(ob,obc,z)*KR/(d0+np.interp(np.log1p(z),Lh,e2))
KZ=1.; KR=1.; KZ=1089.92/zst(.02237,.14237); KR=144.43/rs(.02237,.14237,1089.92)   # Planck 2018 table 2, last column of TT,TE,EE+lowE+lensing
rdrag=lambda ob,obc:147.05*(ob/.02236)**-.13*(obc/.1432)**-.23*(3.044/3.04)**-.1
bm=[l.split() for l in open(D+'bao/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt') if not l.startswith('#')]; bz=np.array([float(x[0]) for x in bm]); bd=np.array([float(x[1]) for x in bm]); bk=[x[2].split('_')[0] for x in bm]
BL=np.linalg.inv(np.linalg.cholesky(np.loadtxt(D+'bao/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt')))
PR={'spa':([1.041003,.02243963,.14097667],[[44.434,4.1749,-79.866],[4.1749,9.8960,-42.219],[-79.866,-42.219,1221.7]]),'desi':([1.041,.02223,.14208],[[66.21,1.2444,-11.929],[1.2444,21.344,-94.001],[-11.929,-94.001,1488.4]])}
def sn_dovekie(sel):
    t=list(csv.DictReader(open(D+'sn/DES-Dovekie/DES-Dovekie_HD.csv'))); f=np.load(D+'sn/DES-Dovekie/covtot_inv_000.npz'); n=len(t); M=np.zeros((n,n)); iu=np.triu_indices(n); M[iu]=f[f.files[1]]; M=np.maximum.reduce([M,M.T]) if 0 else M+M.T-np.diag(M.diagonal()); C=np.linalg.inv(M)
    v=np.array([[float(r['zHD']),float(r['zHEL']),float(r['MU']),int(r['IDSURVEY'])] for r in t]); k=sel(v[:,3],v[:,0]); return v[k],C[k][:,k]
def sn_panplus(sel,fn='sn/PantheonPlus/Pantheon+SH0ES.dat'):
    t=[l.split() for l in open(D+fn) if l.strip() and l[0]!='#']; h=t[0]; v=np.array([[float(r[h.index(c)]) for c in('zHD','zHEL','m_b_corr','IDSURVEY')] for r in t[1:]]); q=np.fromstring(open(D+'sn/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov').read(),sep='\n'); n=int(q[0]); C=q[1:].reshape(n,n); k=sel(v[:,3],v[:,0])&(v[:,0]>.01); return v[k],C[k][:,k]
def prep(parts,own):  # own: a zero point for each telescope; else one per list
    out=[]
    for v,C in parts:
        g=v[:,3] if own else 0*v[:,3]; W=np.linalg.inv(np.linalg.cholesky(C)); G=np.array([(g==u)*1. for u in np.unique(g)]).T; out.append((np.log1p(v[:,0]),v[:,2]-5*np.log10(1+v[:,1])-25,W,W@G))
    return out
def score(parts,own,cmb='spa',dw=.05,dwa=.1,verbose=0,box=(-3,1,-3,2)):
    S=prep(parts,own); m0,C0=PR[cmb]; m0=np.array(m0); CI=np.linalg.inv(np.linalg.cholesky(np.array(C0)*1e-9)); LB=np.log1p(bz)
    Q=[np.linalg.qr(s[3])[0] for s in S]      # explicit zero points solved exactly at each step (linear parameters)
    ldg=sum(np.log(np.linalg.svd(s[3],compute_uv=0)).sum() for s in S)
    def res(p,w0,wa,sn):
        ob,obc,H0=p; m=model(ob,obc,H0,w0,wa); r=[CI@(np.array([theta(ob,obc,m),ob,obc])-m0)]; dm=np.interp(LB,Lg,m[0]); dh=np.interp(LB,Lg,m[1])
        q=np.where([k=='DV' for k in bk],(bz*dm*dm*dh)**(1/3),np.where([k=='DM' for k in bk],dm,dh))/rdrag(ob,obc); r.append(BL@(q-bd))
        if sn:
            for (lz,y,W,_),q in zip(S,Q): u=W@(y-5*np.log10(np.interp(lz,Lg,m[0]))); r.append(u-q@(q.T@u))
        return np.concatenate(r)
    st=np.array([2e-5,2e-4,.05])
    def lap(w0,wa,sn,p):
        for it in range(5):
            r=res(p,w0,wa,sn); J=np.array([(res(p+st*e,w0,wa,sn)-res(p-st*e,w0,wa,sn))/(2*st[i]) for i,e in enumerate(np.eye(3))]).T; H=J.T@J; d=-np.linalg.solve(H,J.T@r); p=p+d
            if (np.abs(d/st)).max()<.05: break
        r=res(p,w0,wa,sn); return -.5*r@r-.5*np.linalg.slogdet(H)[1],p,r@r
    out={}
    L0=lap(-1,0,False,np.array([.0224,.141,68.]));L1=lap(-1,0,True,L0[1])
    a=[];b=[];cs=[];pts=[]
    for w0 in np.arange(box[0],box[1]+1e-9,dw):
        if w0<-1.4 or w0>.6: continue
        p=None
        for wa in np.arange(box[2],box[3]+1e-9,dwa):
            if w0+wa>=0 or abs(wa+3.2*(w0+1)-.1)>1.9: continue     # far outside the posterior; edge weight is printed as a check
            try:
                h0=np.clip(68.-14*(w0+1)-3.5*wa,55,80) if p is None else p[2]; u=lap(w0,wa,False,np.array([.0224,.141,h0])); p=u[1]; v=lap(w0,wa,True,p)
            except (np.linalg.LinAlgError,FloatingPointError): continue
            a.append(u[0]);b.append(v[0]);cs.append(v[2]);pts.append((w0,wa,u[2]))
    a=np.array(a);b=np.array(b);pts=np.array(pts); ed=np.exp(a-a.max())[np.abs(np.abs(pts[:,1]+3.2*(pts[:,0]+1)-.1)-1.9)<.11].sum()/np.exp(a-a.max()).sum()
    # trapezoid weight 1/2 on the prior edge wa=box[2]
    w=np.where(np.abs(pts[:,1]-box[2])<1e-6,.5,1.); I=lambda x:np.log((np.exp(x-x.max())*w).sum())+x.max()
    s=(I(b)-I(a))-(L1[0]-L0[0]); W=np.exp(a-a.max())*w; W/=W.sum()
    if verbose: print('   grid',len(a),'edge weight %.4f'%ed,'w0 %.3f wa %.2f'%(W@pts[:,0],W@pts[:,1]),'dchi2 without SN %.2f with SN %.2f'%(pts[:,2].min()-L0[2],min(cs)-L1[2]),'theta scale KZ %.5f KR %.5f'%(KZ,KR),flush=True)
    return s
