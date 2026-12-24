from hbx import *; import collections
s=''.join(open(F2+'pages/verdicts.txt').read().split()); key=json.load(open(F2+'pages/key.json')); assert len(s)==len(key),(len(s),len(key))
T=collections.defaultdict(collections.Counter); eye={}; rep={}
for n,c in enumerate(s,1):
    k,i,_=key[str(n)]; T[k][c]+=1
    if k=='pass': eye[i]=c
    if k=='repeat': rep[i]=c
    if k.startswith('scr') and c in 'ye': print('scrambled called clear:',n,i,_)
for k in T: print(k,dict(T[k]))
g=lambda c: 'y' if c in 'ye' else c
print('repeats same',sum(g(eye[i])==g(rep[i]) for i in rep),'of',len(rep),[(eye[i],rep[i]) for i in rep if g(eye[i])!=g(rep[i])]); json.dump(eye,open(F2+'out/eye.json','w'))
D={(o:=json.loads(l))['id']:o for l in open(F2+'out/stars.jsonl')}; print('eye against program eclipses',collections.Counter((eye[i],bool(D[i]['ecl'])) for i in eye)); L=[i for i in eye if g(eye[i])=='y']; print('clear',len(L),'not ruled by eclipses',sum(not D[i]['edom'] for i in L),'inside selection',sum(D[i]['sel'] and not D[i]['edom'] for i in L))
o=sorted([i for i in L if not D[i]['edom']],key=lambda i:-D[i]['z'])+sorted([i for i in L if D[i]['edom']],key=lambda i:-D[i]['z']); open(F2+'out/pixlist.txt','w').write('\n'.join(o)); z=np.array([D[i]['z'] for i in eye]); c=np.array([g(eye[i]) for i in eye])
for a,b in ((2,3),(3,5),(5,10),(10,30),(30,1e9)): m=(z>=a)&(z<b); print('z',a,b,'stars',m.sum(),'clear',(c[m]=='y').sum(),'doubtful',(c[m]=='m').sum(),'none',(c[m]=='n').sum())
