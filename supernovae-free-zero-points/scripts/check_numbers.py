"""Compares every number of the paper with the outputs of the programs. python check_numbers.py
1. numbers.tex is made again from the logs and must be the same. 2. Every key used in the text exists. 3. Every number typed by hand in the text is listed in tables/typed_numbers.csv with its source, and the check given there holds. 4. The tables are counted."""
import re,os,csv,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from math import exp,log
from paper_numbers import values,ROOT
bad=0
def say(ok,t):
    global bad; bad+=not ok
    if not ok or t[0]!=' ': print('ok  ' if ok else 'BAD ',t)
o=values(); V=lambda k:float(o[k][0]); tex=open(os.path.join(ROOT,'tex','paper.tex'),encoding='utf8').read()
have=dict(re.findall(r'csname v@(.*?)\\endcsname\{(.*?)\}',open(os.path.join(ROOT,'tex','numbers.tex')).read())); say(have=={k:v[0] for k,v in o.items()},'numbers.tex agrees with the logs, %d numbers'%len(o))
used=set(re.findall(r'\\V\{(.*?)\}',tex)); used.discard('#1'); say(not used-set(o),'%d of them are used in the text; unknown: %s'%(len(used),sorted(used-set(o)) or 'none'))
body=tex[tex.index('\\title'):tex.index('\\section*{Acknowledgements}')]
t=re.sub(r'\\V\{.*?\}','<V>',body); t=re.sub(r'\\(cite[a-z]*|ref|label|url|href|includegraphics)(\[[^\]]*\])*\{.*?\}','<R>',t); t=re.sub(r'\\begin\{minipage\}(\[t\])?\{.*?\}|\\begin\{(figure|table|tabular)\}(\[.\])?|\\setlength\{.*?\}\{.*?\}|\\multicolumn\{\d\}|\\cmidrule\S*|\\\\\[\d+pt\]|w_0|w_a|\\normalsize\S*','<F>',t); t=re.sub(r'\s+',' ',t)
cov=[False]*len(t); rows=list(csv.DictReader(open(os.path.join(ROOT,'tables','typed_numbers.csv'),encoding='utf8')))
for r in rows:
    f=[m.start() for m in re.finditer(re.escape(r['text']),t)]; say(bool(f),'  typed text found: '+r['text'])
    for a in f: cov[a:a+len(r['text'])]=[True]*len(r['text'])
    if r['check']: say(bool(eval(r['check'],{'V':V,'exp':exp,'log':log,'abs':abs,'round':round,'max':max,'min':min})),'  check of "%s": %s'%(r['text'],r['check']))
miss=[t[max(0,m.start()-45):m.end()+25] for m in re.finditer(r'\d[\d,.]*',t) if not cov[m.start()]]; say(not miss,'%d typed passages, numbers without a source: %d'%(len(rows),len(miss)))
for m in miss: print('      ...'+m)
T=lambda f:list(csv.DictReader(open(os.path.join(ROOT,'tables',f),encoding='utf8')))
c=T('light_curves.csv'); say(len(c)==3010 and len({x['supernova'] for x in c})==2882,'light_curves.csv: 3010 light curves of 2882 supernovae'); s=T('surveys.csv'); say(len(s)==20 and sum(int(x['light_curves']) for x in s)==3010 and len({x['telescope_group'] for x in s})==11,'surveys.csv: 20 codes, 11 telescope groups, 3010 light curves')
pd=[x for x in c if x['list']=='DES-Dovekie']; say(len(pd)==1623 and sum(float(x['zHD'])<.3 for x in pd)==206,'DES: 1623 supernovae, 206 below z 0.3')
print('ALL NUMBERS AGREE' if not bad else '%d PROBLEMS'%bad); sys.exit(bad>0)
