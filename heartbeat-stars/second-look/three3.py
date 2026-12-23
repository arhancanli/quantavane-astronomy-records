"""the three stars of Kadlec's table: does the reason given there hold in our data? base = published search again; edge = points within 0.5 d of an end of a stretch thrown away; dip = every point of the dip near closest approach cut out; hump = dips cut, only the brightening left. Each time the whole search with 40 wrong periods. Then dip-only models."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from common3 import *
import itertools,time; X3={'2168165633517159424':'365489252','1808373856612878464':'51223058','2203762361132796800':'405590521'}; out={}; LOAD=T.load
def stretches(t,sec,gap=.3): return np.r_[0,np.nonzero((np.diff(t)>gap)|(np.diff(sec)!=0))[0]+1,len(t)]
def search(i,q,nr=40):
    z=np.load(H+f'data/lc/{i}.npz'); T.load=lambda *a,**k:(z['t'][q],z['p'][q],z['s'][q],z['sec'][q],str(z['prov']),str(z['tic']),int(z['ns'])); r=T.one(Q[i],nr); v=S.verdict(r); T.load=LOAD; return dict(PASS=bool(v['ok'] and v['wok'] and v['z']>2),z=round(float(v['z']),2),dw=v['dw'],S=v['S'],s2i=v['s2i'],npas=v['npas'],P=round(v['P'],4),T0=round(v['T0'],3),nm=v['nm'],n=int(q.sum()),wok=bool(v['wok']),ok=bool(v['ok']))
for i,tic in X3.items():
    r=R[i]; v=S.verdict(r); t,y,sec=curve(i,v['nm']); o=out[tic]=dict(no=C[i]['no'],P=v['P'],T0=v['T0'],e=r['e'],w=r['w'],prov=r['prov'],ecl_published=D[i]['ecl']); allq=np.ones(len(t),bool); print(tic,C[i]['no'],o['prov'],'START',time.ctime(),flush=True)
    o['base']=search(i,allq); cut=stretches(t,sec); q=allq.copy()
    for a,b in zip(cut[:-1],cut[1:]): q[a:b]&=(t[a:b]>t[a]+.5)&(t[a:b]<t[b-1]-.5)
    o['edge']=search(i,q); x=(t-v['T0'])/v['P']; cy=np.floor(x+.5); ph=x-cy; o['passages']=[]
    for u in np.unique(cy):
        g=(cy==u)&(np.abs(ph)<.1)
        if g.sum()<5: continue
        d=np.min(np.abs(t[cut[np.searchsorted(cut,np.nonzero(g)[0][0],'right')-1]]-(v['T0']+u*v['P']))) ; k=np.searchsorted(cut,np.nonzero(g)[0][0],'right'); a,b=t[cut[k-1]],t[cut[min(k,len(cut)-1)]-1]; tp=v['T0']+u*v['P']; o['passages'].append([int(sec[g][0]),round(float(tp-a),2),round(float(b-tp),2),int(g.sum())])
    Y=np.full(len(t),np.nan)
    for a,b in zip(cut[:-1],cut[1:]):
        if t[b-1]-t[a]<1.5: continue
        w=np.ones(b-a,bool)
        for _ in range(3): p=np.polyfit(t[a:b][w]-t[a],y[a:b][w],1); e=y[a:b]-np.polyval(p,t[a:b]-t[a]); w=np.abs(e)<5*1.4826*np.median(np.abs(e))+1e-9
        Y[a:b]=e
    b=np.linspace(-.5,.5,121); m=np.array([np.nanmedian(Y[(ph>=l)&(ph<h)]) if ((ph>=l)&(ph<h)&np.isfinite(Y)).sum()>1 else np.nan for l,h in zip(b[:-1],b[1:])]); bc=(b[:-1]+b[1:])/2; base=np.nanmedian(m[np.abs(bc)>.2]); near=np.abs(bc)<.15; j=int(np.nanargmin(np.where(near,m,np.nan))); dep=base-m[j]; lo=hi=j
    while lo>0 and m[lo-1]<base-.25*dep: lo-=1
    while hi<119 and m[hi+1]<base-.25*dep: hi+=1
    o['dip']=dict(phase=round(float(bc[j]),4),depth_ppt=round(float(dep*1e3),2),width_days=round(float((hi-lo+1)/120*v['P']),2),hump_ppt=round(float((np.nanmax(np.where(near,m,np.nan))-base)*1e3),2)); wd=1/24/v['P']; dq=~((ph>b[lo]-wd)&(ph<b[hi+1]+wd)); o['dip']['points_cut']=int((~dq).sum()); o['dipcut']=search(i,dq)
    # dip-only models on the published fit
    F=T.Fit(t,y,sec,r['e'],r['w']); xx=(F.t-v['T0'])/v['P']; p=xx-np.floor(xx+.5); w1=F.wt[:,None]; pj=lambda B:(B*w1)-F.Q@(F.Q.T@(B*w1))
    def rs(B): B=pj(B); c=np.linalg.lstsq(B,F.r,rcond=None)[0]; e=F.r-B@c; return float(e@e),c
    bb=np.array([np.interp(p,F.ph,a) for a in F.B]).T; nu=np.unwrap(T.kep(r['e'])[1]); rr=T.kep(r['e'])[2]; n_=np.interp(p,F.ph,nu); r2=np.interp(p,F.ph,rr**-2); ht=np.c_[bb[:,0],r2,r2*np.sin(n_+F.w)]; n=len(F.r)
    def dip(c0,hw,fl): d=np.abs((p-c0+.5)%1-.5); return -np.clip((hw-d)/max(hw*(1-fl),1e-4),0,1)
    grid=list(itertools.product(np.arange(-.15,.1501,.005),(.008,.012,.018,.025,.035,.05,.07),(0.,.5))); 
    def best(B): return min(((lambda s: (s[0] if s[1][-1]>0 else 9e9,c0,hw,fl,float(s[1][-1]*1e6)))(rs(np.c_[B,dip(c0,hw,fl)])) for c0,hw,fl in grid),key=lambda z:z[0])
    d0=best(ht); d1=best(np.c_[bb,ht[:,1:]]); s_t=rs(bb)[0]; s_h=rs(ht)[0]; G=lambda a,b_: round(float(np.log(a/b_)*n/6),1); o['models']=dict(n=n,tide=round(1-s_t/float(F.r@F.r),4),heat=round(1-s_h/float(F.r@F.r),4),heat_dip=round(1-d0[0]/float(F.r@F.r),4),tide_heat_dip=round(1-d1[0]/float(F.r@F.r),4),gain_of_tide_over_dip_and_heat=G(d0[0],d1[0]),tide_alone_against_dip_and_heat=G(d0[0],s_t),dip_in_nontide=[round(float(z),4) for z in d0[1:]],dip_beside_tide=[round(float(z),4) for z in d1[1:]]); print(json.dumps(o),flush=True)
json.dump(out,open(W+'three3.json','w'),indent=1); print('RESULT three3',len(out),time.ctime())
