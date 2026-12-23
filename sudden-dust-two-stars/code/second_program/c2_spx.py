"""check2: SPHEREx 2025-26, 2.4 to 5 micron: light of J085453 and J184714 against field stars in the same small picture. args: get | ana"""
import json,os,sys,csv,io,time,random,ssl,certifi,urllib.request,urllib.parse,numpy as np,warnings; warnings.filterwarnings('ignore')
S='scratch/c2b/'; C=ssl.create_default_context(cafile=certifi.where()); T=dict(J085453=(133.72105,-41.44300),J184714=(281.80903,19.66650)); os.makedirs(S+'spx',exist_ok=True)
get=lambda u,to=60: urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=to,context=C)
L=[x for x in json.load(open(S+'spx.json')) if x['name'] in T and x['energy_bandpassname'][-1] in '456' and x['uri']]; random.Random(4).shuffle(L)
seen=set(); L=[x for x in L if not((x['name'],x['obs_id'],x['energy_bandpassname']) in seen or seen.add((x['name'],x['obs_id'],x['energy_bandpassname'])))]
def fn(x): return S+f"spx/{x['name']}_{x['obs_id']}_{x['energy_bandpassname'][-2:]}.part"
if sys.argv[1]=='get':
    print('START images',len(L),flush=True); tot=0; t0=time.time(); full={}
    for n,(a,d) in T.items():
        f=S+f'aw_{n}.csv'
        if not os.path.exists(f): open(f,'w').write(get('https://irsa.ipac.caltech.edu/TAP/sync?'+urllib.parse.urlencode(dict(FORMAT='csv',QUERY=f"select ra,dec,w1mpro,w2mpro,h_m_2mass,k_m_2mass,w1sigmpro,w2sigmpro,cc_flags,ext_flg from allwise_p3as_psd where contains(point('ICRS',ra,dec),circle('ICRS',{a},{d},0.045))=1 and w1mpro<14.5")),100).read().decode())
    k={n:0 for n in T}
    for x in L:
        a,d=T[x['name']]; D=x['energy_bandpassname'][-2:]
        if k[x['name']]>=120 or os.path.exists(fn(x)): continue
        u='https://irsa.ipac.caltech.edu/'+x['uri']+f'?center={a},{d}&size=0.055'
        try:
            if D not in full and not os.path.exists(S+f'spx/full_{D}.fits'): b=get(u,120).read(); open(S+f'spx/full_{D}.fits','wb').write(b); full[D]=1; open(fn(x),'wb').write(b[:150000]); tot+=len(b)
            else:
                b=b''; r=get(u)
                while len(b)<90000:
                    c=r.read(16384)
                    if not c: break
                    b+=c
                r.close(); open(fn(x),'wb').write(b); tot+=len(b)
            k[x['name']]+=1
        except Exception as e: print('ERR',x['name'],x['obs_id'],repr(e)[:80],flush=True); time.sleep(2)
        if sum(k.values())%20==0: print(k,'%.1f MB %.0f s'%(tot/1e6,time.time()-t0),flush=True)
        if tot>8e7: break
    print('RESULT spx get end',k,'%.1f MB'%(tot/1e6),flush=True)
else:
    from astropy.io import fits; from astropy.wcs import WCS
    WV={}
    for D in ('D4','D5','D6'):
        h=fits.open(S+f'spx/full_{D}.fits'); w=h['WCS-WAVE'].data; WV[D]=(w['X'][0].astype(float),w['Y'][0].astype(float),w['VALUES'][0][:,:,0].astype(float))
    from scipy.interpolate import RegularGridInterpolator as RG
    lam=np.array([1.662,2.159,3.353,4.603]); z0=np.array([1024.,666.7,309.54,171.787])*1e3; BAD=sum(1<<b for b in (0,1,2,6,7,9,10,11,14,15,17,19)); O=[]
    for n,(ra,de) in T.items():
        A=[r for r in csv.DictReader(open(S+f'aw_{n}.csv')) if r['w2mpro'] and r['k_m_2mass'] and r['h_m_2mass']]; P=np.array([[float(r['ra']),float(r['dec']),float(r['h_m_2mass']),float(r['k_m_2mass']),float(r['w1mpro']),float(r['w2mpro'])] for r in A]); cd=np.cos(np.radians(de)); sep=np.hypot((P[:,None,0]-P[None,:,0])*cd,P[:,None,1]-P[None,:,1])*3600; t=np.argmin(np.hypot((P[:,0]-ra)*cd,P[:,1]-de)); iso=[k for k in range(len(P)) if k!=t and P[k,4]<min(P[t,4]+1.,12.8) and all(sep[k,j]>22 or P[j,4]>P[k,4]+3 for j in range(len(P)) if j!=k) and sep[k,t]>25]; print(n,'field stars',len(iso),'neighbours of the target within 20 arcsec (sep, W1):',[(round(float(sep[t,j]),1),P[j,4]) for j in np.argsort(sep[t]) if 0<sep[t,j]<20])
        for x in L:
            if x['name']!=n or not os.path.exists(fn(x)): continue
            D=x['energy_bandpassname'][-2:]
            try:
                h=fits.open(io.BytesIO(open(fn(x),'rb').read()),ignore_missing_end=True,ignore_missing_simple=True); H=h[1].header; im=h[1].data.astype(float); fl=h[2].data; im[(fl&BAD)!=0]=np.nan; w=WCS(H)
            except Exception as e: continue
            xy=np.array(w.all_world2pix(P[:,0],P[:,1],0)).T; yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]; X,Y,V=WV[D]; f=[]
            for k in [t]+iso:
                r=np.hypot(xx-xy[k,0],yy-xy[k,1]); m=r<1.7; an=(r>3.5)&(r<7)
                if m.sum()<7 or not np.isfinite(im[m]).all() or np.isfinite(im[an]).sum()<40: f.append(np.nan); continue
                sk=np.nanmedian(im[an]); f.append((im[m]-sk).sum())
            o=(1-H['CRPIX1A']+xy[t,0],1-H['CRPIX2A']+xy[t,1]) if 'CRPIX1A' in H else (xy[t,0],xy[t,1]); l=float(RG((Y,X),V,bounds_error=False,fill_value=None)([[o[1]+1,o[0]+1]])[0]); pred=np.array([np.exp(np.interp(np.log(l),np.log(lam),np.log(z0*10**(-.4*P[k,2:6])))) for k in [t]+iso]); nb=[j for j in range(len(P)) if j!=t and sep[t,j]<20]; G=[]
            for j in nb:                                                   # share of a neighbour's light in the target's aperture, measured on the field stars of the same picture
                q_=[]
                for i,k in enumerate(iso):
                    if not np.isfinite(f[i+1]): continue
                    dx,dy=xy[j]-xy[t]; r=np.hypot(xx-xy[k,0]+dx,yy-xy[k,1]+dy); m=r<1.7; an=(np.hypot(xx-xy[k,0],yy-xy[k,1])>3.5)&(np.hypot(xx-xy[k,0],yy-xy[k,1])<7)
                    if m.sum()>=7 and np.isfinite(im[m]).all(): q_.append((im[m]-np.nanmedian(im[an])).sum()/f[i+1])
                G.append(np.median(q_) if len(q_)>1 else np.nan)
            add=sum(g*np.exp(np.interp(np.log(l),np.log(lam),np.log(z0*10**(-.4*P[j,2:6])))) for g,j in zip(G,nb)); 
            if nb and not np.isfinite(add): continue
            own=pred[0]; pred[0]+=add; f=np.array(f)/pred
            if np.isfinite(f[0]) and np.isfinite(f[1:]).sum()>=3: c=np.nanmedian(f[1:]); O.append((n,2000+(float(H['MJD-AVG'])-51544.5)/365.25,l,(f[0]/c-1)*pred[0]/own,1.48*np.nanmedian(abs(f[1:]/c-1))/1))
        q=[o for o in O if o[0]==n]
        for lo,hi in ((2.4,2.9),(2.9,3.3),(3.3,3.8),(3.8,4.2),(4.2,4.6),(4.6,5.05)):
            z=np.array([[o[1],o[3]] for o in q if lo<=o[2]<hi]); 
            if len(z)>3: print('  %s %.1f-%.1f um n%d light against the quiet star %+.0f%% +- %.0f%%'%(n,lo,hi,len(z),100*np.median(z[:,1]),100*1.25*1.48*np.median(abs(z[:,1]-np.median(z[:,1])))/np.sqrt(len(z))))
    json.dump(O,open(S+'spx_out.json','w'))
