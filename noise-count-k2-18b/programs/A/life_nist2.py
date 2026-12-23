import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,re,time,os,shutil,urllib.request
sys.path.insert(0,ROOT+'A')
from life_molecules import S
D=ROOT+'data/nist/'; log=open(ROOT+'data/life_nist.log').read()
def g(u):
    time.sleep(5.1)
    try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=60).read().decode('latin-1')
    except Exception as e: return ''
bad=[]; done=0
for n,c in S.items():
    f=D+c+'.jdx'
    if not os.path.exists(f): continue
    t=open(f,encoding='latin-1').read(); epa='EPA' in t or 'NIST MASS SPEC' in t.upper(); dx=re.search(r'##DELTAX=(\S+)',t); dx=abs(float(dx[1])) if dx else 0
    if dx>=3.5 or epa: continue
    m=re.search(r'\n'+re.escape(n)+' '+c+r' .*?\| \[(.*?)\] \[(.*?)\]','\n'+log); idx=[int(i) for i in m[1].split(',')] if m and m[1] else [0]; used=re.search(r'-> \((\d+),',log[m.start():m.start()+600]) if m else None; used=int(used[1]) if used else -1; got=False
    for i in idx[:4]:
        if i==used: continue
        j=g(f'https://webbook.nist.gov/cgi/cbook.cgi?JCAMP=C{c}&Index={i}&Type=IR'); st=re.search(r'##STATE=(.*)',j); d=re.search(r'##DELTAX=(\S+)',j)
        if '##XYDATA' in j and st and 'gas' in st[1].lower() and d and abs(float(d[1]))>=3.5: shutil.copy(f,f+'.coblentz'); open(f,'w').write(j); got=True; break
    done+=got; (bad.append(n) if not got else None); print(n,c,'dx',dx,'->','EPA' if got else 'stays',flush=True)
print('RESULT replaced',done,'left',len(bad),bad,time.ctime())
