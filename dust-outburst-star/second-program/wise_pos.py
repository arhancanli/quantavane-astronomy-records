"""usage: wise_pos.py LABEL before_visits after_visits. Changed light, each scan sense (even = February, odd = August visits) on its own, so that the turned beam cancels."""
import sys; sys.path.insert(0,'./code')
import numpy as np,json
from wise_diff import position,picture
from wise_fit import Band,S,H
lab=sys.argv[1]; k=int(lab[1:])-1; bf=[int(x) for x in sys.argv[2].split(',')]; af=[int(x) for x in sys.argv[3].split(',')]; res={}
for b in (1,2):
    s=Band(b); R=[]; 
    for t,nm in ((0,'Feb'),(1,'Aug')):
        B0=[v for v in bf if v%2==t]; A0=[v for v in af if v%2==t]; fr=np.isin(s.visit,B0+A0); p,e,_=position(s,k,B0,frames=fr)
        o=s.fit(k,split=tuple(p),refv=B0,frames=fr,dip=True); dF=float(np.nanmedian([o['F'][np.where(o['vis']==v)[0][0]] for v in A0])); one=[]
        for v in A0: q,eq,_=position(s,k,B0,frames=np.isin(s.visit,B0+[v]),start=p); one.append(q) if eq[0]<5 else None
        one=np.array(one); inj=[]
        for c in range(12,60):
            if s.ok[:,c].sum()<150: continue
            old=s.P[:,c].copy()
            for m in np.where(np.isin(s.visit,A0))[0]:
                if s.ok[m,c]: x,y=s.XY[m,s.ids[c]]+s.sh[m]-s.O[m,c]; s.P[m,c]+=(dF*s.ev(m,(s.xx-x).ravel(),(s.yy-y).ravel()).reshape(s.xx.shape)).astype(np.float32)
            q,eq,_=position(s,c,B0,frames=fr); s.P[:,c]=old; inj.append(q) if eq[0]<5 else None
            if len(inj)>=8: break
        inj=np.array(inj); si=1.4826*np.median(np.abs(inj-np.median(inj,0)),0); vs=one.std(0,ddof=1)/np.sqrt(len(one)) if len(one)>2 else np.array([9.,9.]); R.append((p,np.maximum(np.maximum(e,si),vs),dF))
        print(lab,'W%d %s'%(b,nm),'E %.3f N %.3f as'%tuple(p),'formal %.3f %.3f'%tuple(e),'visit-to-visit %.3f %.3f (n %d)'%(*vs,len(one)),'dF/scale %.2f mJy'%(dF/s.scale),'| injection median',np.round(np.median(inj,0),3),'scatter',np.round(si,3),flush=True)
        P=picture(s,k,B0,A0); np.save(S+'pic_%s_w%d_%s.npy'%(lab,b,nm),np.array(P)/s.scale); D=P[1]-P[0]; g=np.arange(-20,21); gx,gy=np.meshgrid(g,g); w=np.hypot(gx,gy)<4; D=D-np.nanmedian(D[np.hypot(gx,gy)>12]); c=np.array([0.,0.])
        for _ in range(30): W=np.exp(-((gx-c[0])**2+(gy-c[1])**2)/2/2.7**2); c=2*np.array([np.nansum(D*W*gx),np.nansum(D*W*gy)])/np.nansum(D*W)-c if _==0 else c+np.array([np.nansum(D*W*(gx-c[0])),np.nansum(D*W*(gy-c[1]))])/np.nansum(D*W)*1.0
        print('   centroid in the difference picture E %.2f N %.2f'%tuple(c),flush=True)
    P_=np.array([r[0] for r in R]); E_=np.array([r[1] for r in R]); w=1/E_**2; p=(P_*w).sum(0)/w.sum(0); e=np.maximum(w.sum(0)**-.5,np.abs(P_[0]-P_[1])/2); i=s.ids[k]; d=(s.X-s.X[i])*3600-p; r=np.hypot(d[:,0],d[:,1])
    print(lab,'W%d both'%b,'E %.3f +- %.3f N %.3f +- %.3f'%(p[0],e[0],p[1],e[1]),'| nearest Gaia: '+'; '.join('%.2f as (%.1f%s)'%(r[j],s.ew1[j],' the star' if j==i else '') for j in np.argsort(r)[:4]),flush=True); res['W%d'%b]=dict(E=p[0],eE=e[0],N=p[1],eN=e[1],dF=[R[0][2]/s.scale,R[1][2]/s.scale])
json.dump(res,open(H+'data/pos_%s.json'%lab,'w'),indent=1); print('RESULT ok')
