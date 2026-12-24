"""Real pointings: every archived exposure of ATLAS and Catalina in 2023 at sky positions 10 degrees apart (CATCH service, one request at a time, resumable).
argv: folder"""
import sys,json,subprocess,os,time,numpy as np
B=sys.argv[1]; out=B+'/data/cover'; os.makedirs(out,exist_ok=True)
SRC=['atlas_haleakela','atlas_mauna_loa','atlas_rio_hurtado','atlas_sutherland','catalina_lemmon','catalina_bigelow']
def grid():
    P=[]
    for d in np.arange(-85,86,10.):
        n=max(1,int(round(36*np.cos(np.radians(d))))); P+=[(round((k+.5*((int(d)//10)%2))*360/n%360,3),d) for k in range(n)]
    return P
if __name__=='__main__':
    P=grid(); U='https://catch-api.astro.umd.edu/fixed?ra=%s&dec=%s&start_date=2023-01-01&stop_date=2024-01-01&radius=0'+''.join('&sources='+s for s in SRC); bad=0; t0=time.time()
    print('START positions',len(P),flush=True); order=np.random.default_rng(1).permutation(len(P)); stop=int(sys.argv[2]) if len(sys.argv)>2 else 10**9; m=0
    for i in order:
        f=out+'/%03d.json'%i
        if os.path.exists(f): continue
        r=subprocess.run(['curl','-s','-m','120','-A','python-client',U%P[i]],capture_output=True).stdout
        try:
            d=json.loads(r); x=d['data']; assert isinstance(x,list) and len(x)==d['count']
            json.dump([[SRC.index(q['source']),round(q['mjd_start'],5),q['maglimit'],q['filter']] for q in x],open(f+'.t','w')); os.rename(f+'.t',f); m+=1; bad=0
        except Exception as e: bad+=1; print('fail',i,P[i],repr(e)[:80],r[:120],flush=True); time.sleep(10)
        if bad>=5: print('RESULT stopped after five failures in a row'); sys.exit(1)
        if m%20==0: print(m,'done, %.0f s'%(time.time()-t0),'last',len(x),'exposures',flush=True)
        if m>=stop: break
        time.sleep(.5)
    print('RESULT files',len([q for q in os.listdir(out) if q.endswith('.json')]),'of',len(P),'%.0f s'%(time.time()-t0),flush=True)
