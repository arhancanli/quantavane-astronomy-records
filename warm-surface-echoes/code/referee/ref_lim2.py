# Referee's limits. ref_lim.py lane|mine [flat]  -> per-event samples of the statistic, then any subset by random pairing. All recipes side by side.
import numpy as np,json,os,sys,time
from scipy.special import i0e
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; EV=json.load(open(E+'data/ev.json')); src=sys.argv[1]; pri=sys.argv[2] if len(sys.argv)>2 else 'gauss'; M=4000 if src=='lane' else 2500; NC=40000; SC=float(os.environ.get('SC','1')); GA=SC*np.r_[np.arange(.01,.2,.01),np.arange(.2,.41,.02)]; AB=SC*np.linspace(0,1,401); REF=tuple(SC*x for x in (.05,.1,.2)); OUT=os.environ.get('OUT','out')
lse=lambda y,p: np.log((p*np.exp(y-y.max(-1,keepdims=True))).sum(-1))+y.max(-1)
def L(z,r,p,A): x=A*r*np.abs(z); return lse(np.log(i0e(x))+x-(A*r)**2/2,p)
def ev(n,sg):
    if src=='lane':
        P=np.load(E+f'data/prep/{n}.npz'); Z=np.load(E+f'data/sealed/{n}.npz'); k={'p':'int+','m':'int-'}[sg]; r=json.loads(str(P['rho']))[k]; g=np.abs(P['B_copy']).max(1)<6; return P['B_'+k][g],Z[k],P['V_'+k],P['ptau'],r
    P=np.load(E+f'check2/{OUT}/{n}.npz'); r=json.loads(str(P['r'])); D=[d for d in ('H1','L1') if 'C_'+d in P.files and (len(sys.argv)<4 or sys.argv[3] in ('both','gate',d))]
    if not D: return None
    R=np.sqrt(sum(r[sg+d] for d in D)); q=np.sqrt(1-P['a']**2); dt=float(P['dt']); st=float(np.sqrt((P['sM']/P['Mf'])**2+(P['a']*P['sa']/q**3/(1+1/q))**2+1e-4)); t=P['lag']/dt-1
    p=np.exp(-.5*(t/st)**2)*(abs(t)<=2*st) if pri=='gauss' else (abs(t)<=float(pri[4:])/100)*1.
    j=(p>0)&(np.arange(len(p))%2==0); p=p[j]/p.sum(); s=lambda k:sum(P[k+sg+'_'+d][...,j] for d in D)/R; bq=s('B'); bq=bq[np.abs(bq).max(1)<6]; return bq,s('G' if len(sys.argv)>3 and sys.argv[3]=='gate' else 'Z'),s('V'),p,R
fn=E+f'check2/{OUT}_{src}_{"_".join(sys.argv[2:]) or "gauss"}.npz'; t=time.time(); res={}
for sg in os.environ.get('SG','pm'):
    for n in EV:
        q=ev(n,sg)
        if q is None: continue
        B,Z,V,p,r=q; rg=np.random.default_rng(int(EV[n]['gps'])%9973+(sg=='m')); b=lambda k:B[rg.integers(len(B),size=k)]
        T0=np.array([L(b(M),r,p,a) for a in REF]); To=np.array([L(Z,r,p,a) for a in REF]); Ti=np.zeros((len(REF),len(GA),M),np.float32)
        for i,A in enumerate(GA):
            z=b(M)+A*np.exp(2j*np.pi*rg.random(M))[:,None]*V[rg.integers(len(V),size=M)]
            for k,a in enumerate(REF): Ti[k,i]=L(z,r,p,a)
        bb=b(200); BL=np.array([np.r_[L(Z,r,p,a),L(bb,r,p,a)] for a in AB],np.float32)
        res[n+sg]=(T0.astype(np.float32),To,Ti,BL,r)
print('samples made in %.0f s, events'%(time.time()-t),len(res)//2,flush=True)
def lims(names,sg,k=1,full=False,seed=1):
    rg=np.random.default_rng(seed); T0=np.zeros(NC); Ti=np.zeros((len(GA),NC)); To=0; BL=0
    for n in names:
        q=res[n+sg]; T0+=q[0][k][rg.integers(M,size=NC)]; To+=q[1][k]; BL=BL+q[3]
        for i in range(len(GA)): Ti[i]+=q[2][k,i][rg.integers(M,size=NC)]
    f=lambda x,y:float(np.interp(-x,-np.minimum.accumulate(y),np.r_[0,GA]))
    raw=lambda t:f(.1,np.r_[(T0<=t).mean(),(Ti<=t).mean(1)]) if (T0<=t).mean()>.1 else 0.; cls=lambda t:f(.1,np.r_[1,(Ti<=t).mean(1)/max((T0<=t).mean(),1/NC)])
    qs=np.quantile(T0,[.16,.5,.84]); o=dict(n=len(names),rho=float(np.sqrt(sum(res[n+sg][4]**2 for n in names))),p=float((T0>=To).mean()),raw=raw(To),CLs=cls(To),CLs_exp=[cls(t) for t in qs],raw_exp=[raw(t) for t in qs]); o['PCL16']=max(o['raw'],o['raw_exp'][0]); o['PCL50']=max(o['raw'],o['raw_exp'][1])
    if full:
        w=BL-BL.max(0); P=np.exp(w); 
        for nm,pr in (('Bflat',1.),('Bplane',AB[:,None])): c=np.cumsum(P*pr,0); u=[float(np.interp(.9,c[:,j]/c[-1,j],AB)) for j in range(c.shape[1])]; o[nm]=u[0]; o[nm+'_exp']=float(np.median(u[1:]))
        o['best']=float(AB[BL[:,0].argmax()])
    return o
R=lambda v:[round(x,3) for x in v] if isinstance(v,list) else round(v,3) if isinstance(v,float) else v
al=[n for n in EV if n+os.environ.get('SG','p')[0] in res]; w=sorted(al,key=lambda n:-res[n+os.environ.get('SG','p')[0]][4]); new=[n for n in al if EV[n]['gps']<1387e6]; O={}
SUB={'all':al,'without GW250114':[n for n in al if n!='GW250114_082203'],'without best three':w[3:],'GW250114 only':['GW250114_082203'],'three best':w[:3],'O1-O3':[n for n in al if EV[n]['gps']<1300e6],'O4a (2023)':[n for n in al if 1300e6<EV[n]['gps']<1390e6],'O4b (2024-Jan 25)':[n for n in al if 1390e6<EV[n]['gps']<1422118818],'O4c (2025)':[n for n in al if EV[n]['gps']>1422118818],'without GW241127':[n for n in al if n!='GW241127_061008']}
for sg in os.environ.get('SG','pm'):
    for k,v in SUB.items():
        v=[n for n in v if n+sg in res]
        if not v: continue
        o=lims(v,sg,full=k=='all'); O[sg+' '+k]=o; print('sign','+' if sg=='p' else '-','%-20s'%k,{a:R(b) for a,b in o.items() if a not in('raw_exp',) or k=='all'},flush=True)
    print('   other reference amplitudes, all: ',{REF[k]:(R(lims(al,sg,k)['raw']),R(lims(al,sg,k)['CLs'])) for k in (0,2)},'other seed CLs',R(lims(al,sg,1,seed=9)['CLs']),flush=True)
json.dump(O,open(fn.replace('.npz','.json'),'w'),indent=1); print('RESULT limits',src,sys.argv[2:],'time %.0f s'%(time.time()-t))
