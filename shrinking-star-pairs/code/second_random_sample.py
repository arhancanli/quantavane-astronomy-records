"""one process: (1) own random samples S1 (0.5-1.6 d) and S0 (0.2-0.5 d) from raw curves of the OGLE server, a loader thread + this thread for the sums; (2) afterwards the first program's fast stars from curves on disk. usage samp.py LIMIT_SECONDS [test]"""
import sys,json,threading,queue,glob; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import second_timing as ref; from second_timing import *
lim=float(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1][0].isdigit() else 0; test=len(sys.argv)>2; t0=time.time(); SEED=20261223
def catalogue():
    C={}
    for f in ('ecl.dat','ell.dat'):
        for l in open(D+'data/'+f):
            try: C[l[:19].strip()]=[float(l[34:48]),float(l[21:27]) if l[21:27].strip() not in ('','-') else 99.]
            except ValueError: pass
    I=[]
    for l in open(D+'data/ident.dat'):
        i=l[:19].strip()
        if i in C: C[i]+= [l[21:24].strip(),l[25:48].strip(),l[67:82].strip()!='' and l[50:66].strip()!='']; I.append(i)
    return C,I
def harm(b,K=6):
    """complex harmonics 1-4 with phase zero at the deeper minimum"""
    g=np.arange(720)/720.; y=feval(b,g,K); p=g[int(y.argmax())]; return [round(float(v),5) for n in range(1,5) for v in ((b[n]-1j*b[K+n])*np.exp(2j*np.pi*n*p)).view(float)] if False else [round(float(v),5) for n in range(1,5) for v in (lambda z:(z.real,z.imag))((b[n]-1j*b[K+n])*np.exp(2j*np.pi*n*p))]
def rd(q): return {k:(round(v,9) if isinstance(v,float) else v) for k,v in q.items() if k not in('b',)}
def measure(i,P0,ty,a3,a4,needfull=True):
    d={}; nb=50 if ty=='NC' else 30; q3=oneset(a3,1/P0,4e-3,nb) if a3 is not None and len(a3)>=60 else None
    if q3: d['s3']=rd(q3); d['h3']=harm(q3['b'])
    if a4 is not None and len(a4)>=60:
        q4=oneset(a4,1/P0,1e-3,nb)
        if q4: d['s4']=rd(q4); d['h4']=harm(q4['b'])
        if q3 and q4:
            d['r']=float(np.log(q3['f']/q4['f'])/(q4['t']-q3['t'])*YR); d['er']=float(np.hypot(q3['ef']/q3['f'],q4['ef']/q4['f'])/(q4['t']-q3['t'])*YR)
            if needfull:
                F=full(np.concatenate([a3,a4]),q3['f'],q3['t'],q4['f'],q4['t'],K=12 if ty=='NC' else 6)
                if F: d['F']=dict(f=F['f'],c=F['c'],d3=F['d3'],tm=F['tm'],chi=float(F['chi']),scat=F['scat'],t=[round(float(v),2) for v in F['ts']],sh=[round(float(v),5) for v in F['sh']],e=[round(float(v),5) for v in F['e']],am=[round(float(v),3) for v in F['am']],n=[int(v) for v in F['n']],good=[int(v) for v in F['good']])
    return d
if __name__=='__main__':
    C,I=catalogue(); rng=np.random.default_rng(SEED); pool=[i for i in I if C[i][4]]
    A=[i for i in pool if .5<C[i][0]<1.6]; B=[i for i in pool if .2<C[i][0]<=.5]; A=[A[k] for k in rng.permutation(len(A))[:4000]]; B=[B[k] for k in rng.permutation(len(B))[:1000]]
    todo=[]; 
    for k in range(1000): todo+=[('S1',x) for x in A[4*k:4*k+4]]+([('S0',B[k])] if k<250 else [])
    f=W+('test.jsonl' if test else 'samp.jsonl'); done=set(json.loads(l)['id'] for l in open(f)) if os.path.exists(f) and not test else set(); first=set(A[:150]); todo=[x for x in todo if x[1] not in done][:20 if test else None]
    print('START pool',len(pool),len(A),len(B),'todo',len(todo),time.ctime(),flush=True); Q=queue.Queue(12); stop=False
    def loader():
        for g,i in todo:
            if stop or ref.nbytes>4.5e8 or time.time()-t0>lim: break
            try:
                a3=fetch('blg',3,i); a4=None
                if i in first: a4=fetch('blg',4,i)
                Q.put((g,i,a3,a4))
            except Exception as e: print('load',i,e,flush=True)
        Q.put(None)
    # the OGLE-IV curve of a suspected fast star is asked for later, by this thread, on its own turn through a lock
    L=threading.Lock(); f0=ref.fetch
    def lf(*a):
        with L: return f0(*a)
    fetch=lf; th=threading.Thread(target=loader,daemon=True); th.start(); n=nf=0; out=open(f,'a')
    # curves already on disk (first program's cache, read only), worked on while the net is slow
    import json as js
    fl=js.load(open(W+'fastlist.json')); rng2=np.random.default_rng(SEED+1); F1=[x[0] for x in fl]; F1=[F1[k] for k in rng2.permutation(len(F1))]; o2=W+('test2.jsonl' if test else 'fast.jsonl'); d2=set(js.loads(l)['id'] for l in open(o2)) if os.path.exists(o2) else set(); ou2=open(o2,'a'); st=set(F1); extra=None; n2=0
    def second():
        """one star of the list; returns False when nothing is left on disk"""
        global n2
        while F1:
            i=F1.pop(0); p=D+'data/lc/'+i+'.npy'
            if i in d2 or not os.path.exists(p) or i not in C: continue
            try: a=np.load(p)
            except Exception: continue
            d2.add(i); P0,mag,ty,pos,_=C[i]; d=dict(id=i,P0=P0,I=mag,ty=ty,pos=pos,fast=int(i in st))
            try: d.update(measure(i,P0,ty,a[a[:,3]<4][:,:3] if False else a[a[:,3]==3][:,:3],a[a[:,3]==4][:,:3]))
            except Exception as e: d['err']=str(e)[:80]
            ou2.write(js.dumps(d,default=float)+chr(10)); n2+=1
            ou2.flush()
            return True
        return False
    left=True; two=False
    while True:
        if left and not two and F1: second()
        try: x=Q.get(timeout=0.02)
        except queue.Empty:
            if left and not second():
                if not two: two=True; F1.extend(sorted(x[:-4] for x in os.listdir(D+'data/lc') if x[:-4] in C and .5<C[x[:-4]][0]<1.6 and x[:-4] not in d2))
                else: left=False
            continue
        if x is None: break
        g,i,a3,a4=x; P0,mag,ty,pos,_=C[i]; d=dict(id=i,g=g,P0=P0,I=mag,ty=ty,pos=pos,n3=0 if a3 is None else len(a3))
        try:
            m=measure(i,P0,ty,a3,None)
            if 's3' in m:
                q=m['s3']; rc=np.log(P0*q['f'])/(7571-q['t'])*YR; ec=np.hypot(q['ef']/q['f'],1.5e-6)/(7571-q['t'])*YR; m['rc']=float(rc); m['erc']=float(ec)
                if a4 is None and abs(rc)>1.5e-6 and abs(rc)>3*ec: a4=fetch('blg',4,i)
                if a4 is not None: m2=measure(i,P0,ty,a3,a4); m2['rc'],m2['erc']=m['rc'],m['erc']; m=m2; nf+=1; np.savez_compressed(W+'raw/'+i+'.npz',a3=a3,a4=a4)
            d.update(m)
        except Exception as e: d['err']=str(e)[:80]
        out.write(json.dumps(d,default=float)+'\n'); n+=1
        if n%20==0: out.flush()
        if n%200==0: print(n,nf,n2,'%.0f MB %.0f s'%(ref.nbytes/1e6,time.time()-t0),flush=True)
    out.close()
    while time.time()-t0<lim and second(): pass
    ou2.close(); print(n2,'RESULT samples',n,'with OGLE-IV',nf,'%.0f MB %.0f s'%(ref.nbytes/1e6,time.time()-t0),time.ctime(),flush=True)
