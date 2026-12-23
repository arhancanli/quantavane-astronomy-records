import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,re,time,os,urllib.request
sys.path.insert(0,ROOT+'A')
from life_molecules import S
D=ROOT+'data/nist/'
def g(u):
    time.sleep(5.2)
    for k in range(3):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=60).read().decode('latin-1')
        except Exception as e:
            if '404' in str(e): return ''
            print('ERR',e,u,flush=True); time.sleep(30)
    return ''
B='https://webbook.nist.gov/cgi/cbook.cgi?'
print('START',time.ctime(),len(S),flush=True); ok=0
for n,c in S.items():
    f=D+c+'.jdx'
    if os.path.exists(f): ok+=1; continue
    p=g(B+f'ID=C{c}&Units=SI&Mask=80')
    t=re.search(r'<title>(.*?)</title>',p,re.S); t=t[1].strip() if t else '?'
    # indices offered on the page
    idx=sorted({int(i) for i in re.findall(r'Type=IR-SPEC(?:&amp;|&)Index=(\d+)',p)}) or [0]
    gas=[int(i) for i,l in re.findall(r'Type=IR-SPEC(?:&amp;|&)Index=(\d+)[^>]*>([^<]*)<',p) if 'gas' in l.lower() or 'vapor' in l.lower()]
    got=False
    for i in (gas+[j for j in idx if j not in gas])[:5]:
        j=g(B+f'JCAMP=C{c}&Index={i}&Type=IR')
        st=re.search(r'##STATE=(.*)',j); st=st[1].strip() if st else '?'
        if '##XYDATA' in j and ('gas' in st.lower() or 'vapor' in st.lower()):
            open(f,'w').write(j); got=True; ok+=1; break
    print(n,c,'|',t[:50],'|',idx,gas,'->',(i,st[:40]) if got else 'NO GAS',flush=True)
print('RESULT',ok,'of',len(S),time.ctime(),flush=True)
