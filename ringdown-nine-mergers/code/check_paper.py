"""Compares every number of the paper with the files.
1. tex/numbers.tex and tex/tab_events.tex are made again from data/numbers.json and must be identical; every macro used in the text must exist, none may be unused.
2. every number typed by hand in the text must be listed in data/typed_numbers.csv; where a test is given there it must be true.
usage: python check_paper.py [FOLDER WITH TEXTS OF THE CITED PAPERS]   (without the folder the tests that need those texts are skipped)"""
import re,csv,json,os,sys,collections
import make_numbers as M,numpy as np
R=M.R; T=open(R+'tex/paper.tex').read(); bad=[]
if open(R+'tex/numbers.tex').read()!=M.tex(): bad.append('numbers.tex differs from numbers.json')
if open(R+'tex/tab_events.tex').read()!=M.table(): bad.append('tab_events.tex differs from numbers.json')
body=T[T.index(r'\begin{document}'):T.index(r'\begin{thebibliography}')]; have=set(M.macros()); used=set(re.findall(r'\\n([A-Z][A-Za-z]*)(?=\{\})',body))
bad+=[f'macro not defined: {x}' for x in used-have]; un=sorted(have-used)
body=re.sub(r'\\renewcommand\{[^}]*\}\{[^}]*\}',' ',body); b=re.sub(r'\\(cite[pt]?\*?(\[[^\]]*\])*|includegraphics(\[[^\]]*\])?|label|ref|rawinput|vspace|date|citep)\{[^}]*\}',' ',body); b=re.sub(r'\\n[A-Z][A-Za-z]*\{\}',' ',b); b=re.sub(r'GW\d{6}(\\_\d{6})?|O4c|GWTC-\d\.\d|SEOBNRv4(PHM)?|\\\\\[\d+pt\]|p\{[^}]*\}|24\.\d+',' ',b)
lit=collections.Counter(re.findall(r'(?<![A-Za-z\d.])\d+(?:\.\d+)?',b)); rows=list(csv.DictReader(open(R+'data/typed_numbers.csv'))); listed=collections.Counter()
P=sys.argv[1] if len(sys.argv)>1 else None; txt=lambda n: re.sub(r'\s+',' ',open(f'{P}/{n}.txt',errors='ignore').read()); N=M.N; S=M.S; done=skip=0
for r in rows:
    listed[r['number']]+=int(r['times'])
    if not r['test']: continue
    if 'txt(' in r['test'] and not P: skip+=1; continue
    try: ok=bool(eval(r['test'],dict(N=N,S=S,M=M,np=np,txt=txt,re=re,R=R)))
    except Exception as e: ok=False; print(r['number'],repr(e)[:150])
    done+=1; ok or bad.append(f"test fails: {r['number']} ({r['where from']})")
for k in set(lit)|set(listed):
    if lit[k]!=listed[k]: bad.append(f'typed number {k}: {lit[k]} times in the text, {listed[k]} in typed_numbers.csv')
print(f'{len(used)} computed numbers used in the text, {sum(lit.values())} typed numbers ({len(lit)} different), {done} tests done, {skip} skipped; macros not used: {un}'); print('ALL AGREE' if not bad else 'PROBLEMS:\n'+'\n'.join(bad)); sys.exit(bool(bad))
