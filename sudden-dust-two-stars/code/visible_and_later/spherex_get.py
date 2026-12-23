"""SPHEREx pictures of TYC 3137-2851-1, bands D3 to D6 (1.6 to 5 micron): small cutouts from IRSA's documented image service, one at a time; the wavelength table of each detector by range request."""
import json,os,sys,time,random,ssl,certifi,urllib.request,urllib.parse
S='scratch/'; W=S+'rel/spx/'; os.makedirs(W,exist_ok=True); C=ssl.create_default_context(cafile=certifi.where()); A,D=299.58151,37.85290; H='https://irsa.ipac.caltech.edu/'
def get(u,to=90,rng=None):
    h={'User-Agent':'python-client'}; 
    if rng: h['Range']='bytes=%d-%d'%rng
    return urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=to,context=C)
L=[x for x in json.load(open(S+'c2b/spx.json')) if x['name']=='J195819' and x['uri'] and x['energy_bandpassname'][-1] in '3456']; seen=set(); L=[x for x in L if not((x['obs_id'],x['energy_bandpassname']) in seen or seen.add((x['obs_id'],x['energy_bandpassname'])))]
random.Random(5).shuffle(L); L.sort(key=lambda x:{'6':0,'5':0,'4':1,'3':2}[x['energy_bandpassname'][-1]]); n5=[x for x in L if x['energy_bandpassname'][-1] in '56'][:110]; n4=[x for x in L if x['energy_bandpassname'][-1]=='4'][:35]; L=[]; 
while n5 or n4: L+=n5[:3]; n5=n5[3:]; L+=n4[:1]; n4=n4[1:]
if not os.path.exists(S+'rel/aw_J195819.csv'): open(S+'rel/aw_J195819.csv','w').write(get(H+'TAP/sync?'+urllib.parse.urlencode(dict(FORMAT='csv',QUERY=f"select ra,dec,w1mpro,w2mpro,h_m_2mass,k_m_2mass,w1sigmpro,w2sigmpro,cc_flags,ext_flg from allwise_p3as_psd where contains(point('ICRS',ra,dec),circle('ICRS',{A},{D},0.045))=1 and w1mpro<14.5")),100).read().decode())
def wave(u,f):
    o=0; 
    for k in range(12):
        b=get(u,60,(o,o+2880*24-1)); 
        if b.status!=206: return 'no range requests'
        b=b.read(); p=0; H1={}
        while True:
            e=False
            for i in range(36):
                c=b[p+80*i:p+80*i+80].decode('ascii','replace')
                if c.startswith('END '): e=True; break
                if c[8:10]=='= ': H1[c[:8].strip()]=c[10:].split('/')[0].strip().strip("' ")
            p+=2880
            if e or p>=len(b): break
        nd=int(H1.get('NAXIS',0)); sz=abs(int(H1['BITPIX']))//8*(int(H1.get('PCOUNT',0))+__import__('math').prod(int(H1[f'NAXIS{j+1}']) for j in range(nd))) if nd else 0; sz=(sz+2879)//2880*2880
        if H1.get('EXTNAME')=='WCS-WAVE': d=get(u,90,(o,o+p+sz-1)).read(); open(f,'wb').write(b' '*0+d); return len(d)
        o+=p+sz
    return 'table not found'
print('START',len(L),flush=True); tot=0; t0=time.time(); k=0
for x in L:
    B=x['energy_bandpassname'][-2:]; f=W+f"{x['obs_id']}_{B}.part"
    try:
        if not os.path.exists(W+f'wave_{B}.bin'): print('wave',B,wave(H+x['uri'],W+f'wave_{B}.bin'),flush=True)
        if os.path.exists(f): continue
        r=get(H+x['uri']+f'?center={A},{D}&size=0.055'); b=b''
        while len(b)<90000:
            c=r.read(16384)
            if not c: break
            b+=c
        r.close(); open(f,'wb').write(b); tot+=len(b); k+=1
    except Exception as e: print('ERR',x['obs_id'],repr(e)[:80],flush=True); time.sleep(2)
    if k%15==0: print(k,'%.1f MB %.0f s'%(tot/1e6,time.time()-t0),flush=True)
print('RESULT spx_get end',k,'%.1f MB'%(tot/1e6),time.ctime(),flush=True)
