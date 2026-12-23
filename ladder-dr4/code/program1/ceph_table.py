"""Cepheid tables of Riess 2021 (field) and Riess 2022b (clusters) from the ar5iv pages -> data/ceph_r21.csv, ceph_r22b.csv, clusters_r22b.csv"""
import re,csv
S=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/pdf_text/');D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
def rows(f,a,b):
    t=open(S+f).read().split('\n'); s=' '.join(x.strip() for x in t[a:b]); return s
s=re.sub(r"V-(339|340)-",r"V\1-",rows("2012.08534.txt",66,1238))
P=re.findall(r'([A-Z][A-Z0-9]*-[A-Z][A-Za-z]{2})\s*(?:\^?\{?([a-z*∗\\ast{}^]*)\}?)?\s*\|((?:[^|]*\|){14})',s)
out=[]
for n,flag,v in P:
    v=[x.strip() for x in v.split('|')][:14]; out.append([n,flag]+v)
print('R21 rows',len(out)); H='name flag logP V sV I sI H sH mW smW FeH pi_r16 s_r16 pi_edr3 s_edr3'.split()
csv.writer(open(D+'ceph_r21.csv','w')).writerows([H]+out)
for o in out:
    if o[1] or len(o)!=16 or not all(re.match(r'^-?[\d.]+$',x) for x in o[2:]): print('odd',o)
s=rows('2208.01045.txt',263,580); print(s[:60])
i=[m.start() for m in re.finditer(r'[A-Z][A-Z0-9]*-[A-Z][A-Za-z]{2}\s*\|',s)]
o2=[[x.strip() for x in s[a:b].split('|')][:15] for a,b in zip(i,i[1:]+[len(s)])]
print('R22b',len(o2)); [print(x) for x in o2]
csv.writer(open(D+'ceph_r22b.csv','w')).writerows(['name logP V sV I sI H sH mW smW FeH pi_r22 s_r22 cluster sample'.split()]+o2)
s=rows('2208.01045.txt',51,251); i=[m.start() for m in re.finditer(r'\| *[A-Z][A-Z0-9]*-[A-Z][A-Za-z]{2} *\|',s)]
for a in i: print(re.sub(r'\s+',' ',s[max(0,a-14):a+75]),end=' ## ')
