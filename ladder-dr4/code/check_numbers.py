"""Checks every number in the paper. (1) numbers.tex and the table of H0 are made again from the output files and must be identical. (2) Every number typed by hand in the text must be in LIT below, with the published statement or the frozen rule it comes from; the number must occur in that sentence. usage: python check_numbers.py [-v]"""
import re,os,sys,csv,subprocess
H=os.path.dirname(os.path.abspath(__file__)); X=H+'/../tex/'; a=[open(X+k).read() for k in('numbers.tex','tab_h0.tex')]; e={k:v for k,v in os.environ.items() if k!='WORK'}
subprocess.run([sys.executable,H+'/make_numbers.py'],check=True,stdout=subprocess.DEVNULL,env=e); b=[open(X+k).read() for k in('numbers.tex','tab_h0.tex')]; bad=0
print('macros and table made again from the outputs:','identical' if a==b else 'DIFFERENT'); bad+=a!=b
t=open(X+'paper.tex').read(); used=set(re.findall(r'\\(N[A-Za-z]+)',t)); have=set(re.findall(r'\\newcommand\{\\(N\w+)\}',b[0])); miss=used-have; print('macros used',len(used),'missing',miss); bad+=len(miss)
t=t[t.index('\\begin{abstract}'):t.index('\\begin{thebibliography}')].replace('\\pm','\\pm ').replace('\\le','\\le ').replace('H_0','Hzero').replace('NGC~4258','NGC'); t=re.sub(r'\\chi\^2|\)\^2|\\uas\$\^2',' ~ ',t)
for p in (r'\\(?:cite[a-z]*|ref|label|url|bibitem)(?:\[[^\]]*\])*\{[^}]*\}',r'\\includegraphics\[[^\]]*\]\{[^}]*\}',r'\\begin\{tabular\}\{[^}]*\}|\\multicolumn\{\d\}\{\w\}',r'\\N[A-Za-z]+',r'\\\\\[2pt\]',r'5--26555',r'\\rawinput\{[^}]*\}',r'J/A\+A/\d+/A\d+'): t=re.sub(p,' ~ ',t)
tok=[(m[0],re.sub(r'\s+',' ',t[max(0,m.start()-45):m.end()+45])) for m in re.finditer(r'(?<![A-Za-z\d.])\d+(?:\\,\d{3})*(?:\.\d+)?',t)]
S=list(csv.DictReader(open(H+'/../data/typed_numbers.csv'))); ok=0; RU={k:re.sub(r'\s+',' ',open(H+'/../rule_program'+k+'.md').read()) for k in '12'}
for r in S:
    if r['source'].startswith('rule') and r['basis'] not in RU[r['source'].split()[1]]: print("basis not in the rule file:",r); bad+=1
    if r['number'] not in re.findall(r'\d+(?:[ ,]\d{3})*(?:\.\d+)?',r['basis'].replace('−','-')) and r['number'].replace('\\,',' ') not in r['basis']: print('number not in its basis:',r); bad+=1
for n,c in tok:
    k=[r for r in S if r['number']==n and re.search(r['context'],c)]
    if k: ok+=1; '-v' in sys.argv and print(f'{n:8s} {k[0]["source"]:28s} {c}')
    else: print('NOT COVERED',n,'|',c); bad+=1
un=[(r['number'],r['context']) for r in S if not any(r['number']==n and re.search(r['context'],c) for n,c in tok)]
print('typed numbers',len(tok),'covered',ok,'| entries not used',un); print('RESULT','all numbers check' if not bad else f'{bad} PROBLEMS'); sys.exit(bool(bad))
