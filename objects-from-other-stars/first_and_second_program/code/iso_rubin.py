"""Rubin: real visits (and the simulated ten-year baseline as control). Interstellar and near-Earth objects laid over every visit; linking rule 'two sightings within 90 minutes on N nights within 15 days'."""
import sys,os,glob,json,sqlite3,numpy as np; sys.path.insert(0,'code'); import iso_core as c
COL=dict(u=2.3,g=.55,r=0.,i=-.2,z=-.3,y=-.35)      # colours against r of a reddish body; V-r=0.25
def load(which):
    z=np.load('data/%s.npz'%which); return {k:z[k] for k in z.files}
class Vis:
    def __init__(s,v,rad=1.75):
        o=np.argsort(v['mjd']); s.mjd=v['mjd'][o]; s.m5=v['m5'][o]; s.col=v['col'][o]; s.see=v['see'][o]; s.t=v['texp'][o]
        a,d=np.radians(v['ra'][o]),np.radians(v['dec'][o]); s.u=np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],1); s.cos=np.cos(np.radians(rad)); s.night=np.floor(s.mjd-.6).astype(int); s.nights=np.unique(s.night); s.lo=np.searchsorted(s.night,s.nights); s.hi=np.searchsorted(s.night,s.nights,side='right')
def survey(posf,H,idx_of_night,vis,active,rng,mode='det',fill=.9,vr=.25,near=2.):
    """posf(i,mjd)->xyz ecliptic for objects i. returns arrays (object, mjd, night) of sightings"""
    O=[];T=[];N=[]
    for n,lo,hi in zip(vis.nights,vis.lo,vis.hi):
        i=idx_of_night(n+1.1)
        if len(i)==0: continue
        tm=.5*(vis.mjd[lo]+vis.mjd[hi-1]); X=posf(i,np.full(len(i),tm)); ra,de,r,D,ph,el=c.sky(X,np.full(len(i),tm)); m=H[i]+c.light(r,D,ph,active)-vr
        k=m<vis.m5[lo:hi].max()+2.6-0
        if not k.any(): continue
        i=i[k]; X2=posf(i,np.full(len(i),tm+.04)); ra2,de2=c.sky(X2,np.full(len(i),tm+.04))[:2]; ra,de,m=ra[k],de[k],m[k]; rt=c.rate(ra,de,ra2,de2,.04)
        a,d=np.radians(ra),np.radians(de); u=np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],1); a,d=np.radians(ra2),np.radians(de2); du=(np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],1)-u)/.04
        cs=u@vis.u[lo:hi].T; reachd=np.cos(np.radians(1.75)+np.minimum(np.radians(rt)*.35,1.)); ii,jj=np.nonzero(cs>reachd[:,None])
        if len(ii)==0: continue
        dt=vis.mjd[lo:hi][jj]-tm; p=u[ii]+du[ii]*dt[:,None]; p/=np.linalg.norm(p,axis=1)[:,None]; inn=(p*vis.u[lo:hi][jj]).sum(1)>vis.cos; ii,jj=ii[inn],jj[inn]
        mm=m[ii]+vis.col[lo:hi][jj]+c.trail(rt[ii],vis.t[lo:hi][jj],vis.see[lo:hi][jj],mode); pr=fill/(1+np.exp((mm-vis.m5[lo:hi][jj])/.12)); s=rng.random(len(ii))<pr; ii,jj=ii[s],jj[s]
        O.append(i[ii]);T.append(vis.mjd[lo:hi][jj]);N.append(np.full(len(ii),n))
    if not O: return np.zeros(0,int),np.zeros(0),np.zeros(0,int)
    return np.concatenate(O),np.concatenate(T),np.concatenate(N)
def linked(O,T,N,n,need=3,win=15,gap=(0.,90/1440.)):
    "objects with tracklets on `need` nights within `win` days; returns mjd of the night on which the rule is met (nan if never)"
    out=np.full(n,np.nan); o=np.lexsort((T,O)); O,T,N=O[o],T[o],N[o]
    same=(O[1:]==O[:-1])&(N[1:]==N[:-1])&(T[1:]-T[:-1]<=gap[1])&(T[1:]-T[:-1]>5e-4)
    if not same.any(): return out
    key=np.unique(np.stack([O[1:][same],N[1:][same]],1),axis=0); A,B=key[:,0],key[:,1]; k=need-1
    if len(A)<=k: return out
    ok=(A[k:]==A[:-k])&(B[k:]-B[:-k]<=win); a,b=A[k:][ok],B[k:][ok]
    for x,y in zip(a[::-1],b[::-1]): out[x]=y
    return out
def iso_run(which,Hs,active,n,seed,mode='det',kin='G',needs=(3,4),tmax=None):
    v=load(which); 
    if tmax: v={k:x[v['mjd']<tmax] for k,x in v.items()}
    vis=Vis(v); t0,t1=vis.mjd[0],vis.mjd[-1]; rows=[]
    n0=n
    for H in Hs:
        n=n0*(5 if (not active and H>=21) else 1); rng=np.random.default_rng(seed+int(100*H)); R=c.reach(H,25.0,active); o,w=c.draw(n,R,rng,kin); tb=c.tin(o,R); B=tb.max(); tp=t0-B+(t1-t0+2*B)*rng.random(n); w=w*(t1-t0+2*B); HH=np.full(n,H)
        lo,hi=tp-tb,tp+tb; O,T,N=survey(lambda i,t:c.pos(o,t-tp[i],i),HH,lambda t:np.nonzero((lo<t)&(hi>t))[0],vis,active,rng,mode)
        L={k:linked(O,T,N,n,k) for k in needs}; rows.append((H,w,len(np.unique(O))*w,*[np.isfinite(L[k]).sum()*w for k in needs])); np.savez('results/%s_%s_%s_H%.1f.npz'%(which,'act' if active else 'inert',mode,H),w=w,**{'t%d'%k:L[k][np.isfinite(L[k])] for k in needs})
        print('%s H %.1f %s %s: per unit density: seen once %.3g, three nights %.3g, four nights %.3g (%d of %d simulated, error %.0f%%)'%(which,H,'active' if active else 'inert',mode,rows[-1][2],rows[-1][3],rows[-1][4],np.isfinite(L[3]).sum(),n,100/np.sqrt(max(1,np.isfinite(L[3]).sum()))),flush=True)
    return rows
if __name__=='__main__':
    which,kind,n=sys.argv[1],sys.argv[2],int(sys.argv[3]); act=kind=='act'; mode=sys.argv[4] if len(sys.argv)>4 else 'det'
    Hs=[6,7,8,9,10,11,12,13] if act else [6,8,10,12,14,15,16,17,18,19,20,21,22,23,24,25]
    iso_run(which,[float(h) for h in Hs],act,n,11,mode)
