from hbx import *; import collections
s=open(F2+'pages/verdicts2.txt').read().strip(); key=json.load(open(F2+'pages/key2.json')); T=collections.defaultdict(collections.Counter); e2={}; D={(o:=json.loads(l))['id']:o for l in open(F2+'out/stars.jsonl')}; cz=[]
for n,c in enumerate(s,1):
    k,i=key[str(n)]; T[k][c]+=1
    if k=='pass': e2[i]=c; cz.append((D[i]['z'],D[i]['npas'],c))
    elif c=='y': print('scrambled called y:',n,i)
print({k:dict(v) for k,v in T.items()}); json.dump(e2,open(F2+'out/eye2.json','w'))
for a,b in ((2,2.5),(2.5,3),(3,4),(4,5)): q=[c for z,_,c in cz if a<=z<b]; print('z',a,b,collections.Counter(q))
