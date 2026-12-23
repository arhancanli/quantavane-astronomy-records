"""check2: open the key AFTER both verdict files are written; join; then the self test (a fake rise put on quiet stars with their own pixels) and the neighbour shares for the claims."""
import json,csv,sys,hashlib,numpy as np
S='scratch/c2b/'; H='collisions/check2/'; sys.path.insert(0,H+'code')
K=json.load(open(S+'KEY_SEALED.json')); print('key sha',hashlib.sha256(open(S+'KEY_SEALED.json','rb').read()).hexdigest()[:16]); A={r['id']:r for r in csv.DictReader(open(H+'verdict_lc.csv'))}; B={}
for r in csv.DictReader(open(H+'verdict_img.csv')): B[r['id'],r['band']]=r
o=open(H+'opened.csv','w'); o.write('id,kind,name,gaia_dr4,G,lc_verdict,sig,t_before,t_after,dW1,dW2,T,T_lo,T_hi,cat_off,cat_eoff,img_W2,img_W2_off,img_W1,img_W1_off\n')
for r in sorted(K,key=lambda r:(r['kind'],r['name'])):
    a=A[r['id']]; b2=B.get((r['id'],'2'),{}); b1=B.get((r['id'],'1'),{}); row=[r['id'],r['kind'],r['name'],r['source_id'],r['g'][:5],a['cls'],a['sig'],a['t_before'],a['t_after'],a['dW1'],a['dW2'],a['T'],a['T_lo'],a['T_hi'],a['off'],a['eoff'],b2.get('verdict',''),b2.get('off',''),b1.get('verdict',''),b1.get('off','')]; o.write(','.join(row)+'\n'); print(*[x for i,x in enumerate(row) if i!=3])
o.close()
import c2_img as M; from astropy.wcs import WCS
C=json.load(open(S+'cen.json')); N=json.load(open(S+'neigh.json')); FD=json.load(open(S+'field.json')); nm={r['id']:r for r in K}; R=[]
for p in C:
    kd=nm[p]['kind']
    if kd not in('quiet','claim'): continue
    for b in (2,1):
        O=M.load(p,b); ra0,de0,pmr,pmd,ep,sid=C[p]; c=np.cos(np.radians(de0)); w=WCS(O['neo7']['i'].header); F=lambda v:(O[v]['n'].data.astype(float),O[v]['i'].data.astype(float)); n7,i7=F('neo7'); q,st=M.fitpsf(i7-np.median(i7),max(1.483*np.median(abs(i7-np.median(i7)))*.3,1)); FX=[g for g in FD if abs(float(g['dec'])-de0)<.045 and abs(float(g['ra'])-ra0)*c<.045]
        for v0,v,yr in (('neo4','neo5',2018.5),('neo7','neo11',2022.9)):
            n0,i0=F(v0); n1,i1=F(v); dn=n1-n0; D=np.where(dn>2,(n1*i1-n0*i0)/np.where(dn>2,dn,1)-i0,0); D-=np.median(D); sg=1.483*np.median(abs(D)); sh,ns,es=M.tie(st,FX,w,yr if v!='neo11' else 2017.5,c); fl=lambda x: float(x) if x else 0.
            G=sorted([g for g in N[p] if g['g'] and fl(g['g'])<18.5],key=lambda g:g['source_id']!=sid); X=np.array([w.wcs_world2pix([[float(g['ra'])+fl(g['pmra'])*(yr-float(g['ref_epoch']))/3.6e6/c,float(g['dec'])+fl(g['pmdec'])*(yr-float(g['ref_epoch']))/3.6e6]],0)[0] for g in G])+sh
            if kd=='quiet':
                bg=np.median(i0)
                for f in (.10,.20,.60): pos,Af,e,chi=M.fit1(D+f*(i0-bg),q,X[0,0],X[0,1],4,sg); pp,A0,_,_=M.fit1(i0-bg,q,X[0,0],X[0,1],4,sg); R.append((b,f,*((pos-pp)*2.75),float(A0),nm[p]['name']))
            else:
                pos,Af,e,chi=M.fit1(D,q,X[0,0],X[0,1],4,sg); cc,xx,yy=M.cut(D,X[0,0],X[0,1],4); near=[j for j in range(len(X)) if np.hypot(*(X[j]-X[0]))*2.75<9]; s=[]
                sys_=np.hypot(sg,.03*np.max(np.abs(cc)))
                for j in near: m=np.c_[M.psf(q,xx-X[j,0],yy-X[j,1]).ravel(),np.ones(cc.size)]; k,*_=np.linalg.lstsq(m,cc.ravel(),rcond=None); s.append((G[j]['g'][:5],round(float(np.hypot(*(X[j]-X[0]))*2.75),1),round(float(((cc.ravel()-m@k)**2).sum()/sys_**2),0)))
                print('CLAIM',nm[p]['name'],'W%d'%b,v,'offset E,N %.2f %.2f'%(-(pos-X[0])[0]*2.75,(pos-X[0])[1]*2.75),'flux %.0f'%Af,'chi2 if on each Gaia star (G, sep, chi2; first = the star):',s[:7],flush=True)
a=np.array([r[:4] for r in R])
for b in (2,1):
    for f in (.1,.2,.6): m=(a[:,0]==b)&(a[:,1]==f); rr=np.hypot(a[m,2],a[m,3]); print('self test W%d rise %.0f%% on %d quiet cases: offset median %.2f, 68%% %.2f, 90%% %.2f arcsec'%(b,100*f,m.sum(),np.median(rr),np.percentile(rr,68),np.percentile(rr,90)))
