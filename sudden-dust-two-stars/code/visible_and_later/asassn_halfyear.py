"""ASAS-SN Sky Patrol V3 (aperture 1.5 pixels): half-year light curve of each star, all cameras and both bands tied by a least squares fit of  ln flux = season + camera/band.  The mean of the quiet stars of the same field, treated in the same way, is taken off."""
import csv,glob,json,sys,numpy as np
D=sys.argv[1] if len(sys.argv)>1 else 'asas/'
def read(f):
    R=[r for r in csv.DictReader(l for l in open(f) if l[0]!='#')]; return R
def binned(f,edge,gap=0.5,nmin=12):
    R=read(f); t=np.array([2000+(float(r['bjd'])-2451545)/365.25 for r in R]); fl=np.array([float(r['flux'] or 'nan') for r in R]); e=np.array([float(r['flux_err'] or 'nan') for r in R]); c=np.array([r['camera']+'_'+r['band'] for r in R]); lim=np.nanmedian(e)*2.5
    o=[]; s=np.floor((t-edge)/gap)
    for cc in np.unique(c):
        for k in np.unique(s[c==cc]):
            m=(c==cc)&(s==k)&np.isfinite(fl)&(e<lim)
            if m.sum()<nmin: continue
            x=fl[m]; med=np.median(x); sd=1.4826*np.median(abs(x-med)); x=x[abs(x-med)<4*sd]; o.append((k,cc,np.log(np.median(x)),max(1.2533*np.std(x)/np.sqrt(len(x))/np.median(x),.004),len(x),t[m].mean()))
    return o
def solve(o,kq):
    K=sorted({x[0] for x in o}); C=sorted({x[1] for x in o}); A=np.zeros((len(o),len(K)+len(C))); y=np.zeros(len(o)); w=np.zeros(len(o))
    for i,x in enumerate(o): A[i,K.index(x[0])]=1; A[i,len(K)+C.index(x[1])]=1; y[i]=x[2]; w[i]=1/x[3]
    for it in range(8):
        p=np.linalg.lstsq(A*w[:,None],y*w,rcond=1e-9)[0]; r=(y-A@p); s0=1.4826*np.median(abs(r))+1e-4; w=1/np.sqrt(np.array([x[3] for x in o])**2+s0**2)/np.sqrt(1+(r/(3*s0))**2)
    s=p[:len(K)]; q=[i for i,k in enumerate(K) if k in kq]; s=s-np.mean(s[q]); t=[np.average([x[5] for x in o if x[0]==k],weights=[x[4] for x in o if x[0]==k]) for k in K]; return {k:(t[i],s[i],s0,sum(x[0]==k for x in o),sum(x[4] for x in o if x[0]==k)) for i,k in enumerate(K)}
OUT={}
for n,edge,tq in (('J195819',2017.25,2017.7),('J085453',2017.4,2018.35)):
    F={n:f'{D}{n}.csv',**{f.split('/')[-1][:-4]:f for f in sorted(glob.glob(D+f'q_{n}_*.csv'))}}; B={k:binned(f,edge) for k,f in F.items()}; kq=[k for k in {x[0] for x in B[n]} if edge+(k+1)*.5<=tq+.06]; Z={k:solve(b,kq) for k,b in B.items()}; Q=[k for k in Z if k!=n]; print('##',n,'quiet bins start',sorted(edge+k*.5 for k in kq),'comparison stars',len(Q)); OUT[n]=[]
    for k in sorted(Z[n]):
        c=np.array([Z[q][k][1] for q in Q if k in Z[q]]); 
        if len(c)<3: continue
        t,s,s0,nc,ne=Z[n][k]; m=np.median(c); rs=[100*(x-np.median(np.delete(c,i))) for i,x in enumerate(c)]; OUT[n].append((float(t),float(100*(np.exp(s-m)-1)),int(nc),int(ne),[round(float(x),1) for x in rs])); print('  %.2f cameras %d visits %d  star %+.1f%%  minus quiet stars %+.1f%%   (quiet stars, each against the other three: %s)'%(t,nc,ne,100*s,100*(np.exp(s-m)-1),' '.join('%+.1f'%x for x in rs)))
    a=np.array([x for o in OUT[n] for x in o[4]]); print('  scatter of the quiet stars %.1f%% (68%%: %.1f%%)'%(a.std(),np.percentile(abs(a),68)))
json.dump(OUT,open('asas_out.json','w'))
