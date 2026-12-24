import sys,json,csv,collections,math,numpy as np; O='./check/'; sys.path.insert(0,O+'code'); from judge import judge,single
M=open(O+'out/marks.txt').read().strip(); K=json.load(open(O+'out/key_look.json')); R={(r['k'],r['id']):r for r in map(json.loads,open(O+'out/runall.jsonl'))}; rc={r['id']:r for r in csv.DictReader(open(O+'out/recount.csv'))}; S=json.load(open(O+'out/sample.json'))
eye={}; T=collections.defaultdict(collections.Counter)
for n,m in enumerate(M,1): k,c,i=K[str(n)]; eye[(k,i)]=m; T[(k,c)][m]+=1
print('look by group'); [print(' ',k,dict(v)) for k,v in sorted(T.items())]
P=collections.defaultdict(collections.Counter)
for (k,i),r in R.items(): P[(k,rc[i]['cls_ref'] if k=='T' else 'all')][judge(r)[0]]+=1
print('program by group'); [print(' ',k,dict(v)) for k,v in sorted(P.items())]
def cp(k,n,a=.05):
    from math import comb
    f=lambda p: sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k+1)); lo,hi=0,1
    for _ in range(60): m=(lo+hi)/2; lo,hi=(m,hi) if f(m)>a else (lo,m)
    return hi
print('SAMPLE'); 
for g,k in (('A','T'),('C','T'),('H','H'),('X','X')):
    L=S[g]; c=collections.Counter((judge(R[(k,i)])[0],eye[(k,i)]) for i in L); print(' ',g,len(L),dict(c),'program yes',sum(v for a,v in c.items() if a[0]=='YES'),'look y',sum(v for a,v in c.items() if a[1]=='y'),'both',c[('YES','y')])
    if g=='A': [print('   not both:',rc[i]['tic'],judge(R[(k,i)]),eye[(k,i)],'z',rc[i]['z'],rc[i]['second']) for i in L if not(judge(R[(k,i)])[0]=='YES' and eye[(k,i)]=='y')]
print('false passes of the program', [(k,i,rc[i]['tic'],rc[i]['cls_ref'],r['shift'],round(judge(r)[2],1),r[judge(r)[1]]['D'],r[judge(r)[1]]['off'],r['PG'],rc[i]['P'],r['e']) for (k,i),r in R.items() if k!='T' and judge(r)[0]=='YES'])
print('nulls called y by eye',[(n,K[str(n)][0],rc[K[str(n)][2]]['tic'],R[(K[str(n)][0],K[str(n)][2])]['shift'],R[(K[str(n)][0],K[str(n)][2])]['PG'],rc[K[str(n)][2]]['P'],judge(R[(K[str(n)][0],K[str(n)][2])])) for n,m in enumerate(M,1) if K[str(n)][0]!='T' and m=='y'])
A=[i for i,r in rc.items() if r['cls_ref']=='A']; c=collections.Counter((judge(R[('T',i)])[0],eye[('T',i)]) for i in A); print('all A: program x look',dict(c))
print('A not YES in the program:'); [print('  ',i,rc[i]['tic'],judge(R[('T',i)]),'eye',eye[('T',i)],'z',rc[i]['z'],'second',rc[i]['second'],{q:(R[('T',i)][q]['D'],R[('T',i)][q]['Dfree'],R[('T',i)][q]['dw'],R[('T',i)][q]['pmax'],R[('T',i)][q]['nmax'],R[('T',i)][q]['npas'],[a[1:] for a in R[('T',i)][q]['sec']]) for q in 'cs' if R[('T',i)].get(q)},'we',round(R[('T',i)]['w_e'],1)) for i in A if judge(R[('T',i)])[0]!='YES']
print('A not y by eye but YES:',[(rc[i]['tic'],eye[('T',i)],rc[i]['z'],round(judge(R[('T',i)])[2],1)) for i in A if judge(R[('T',i)])[0]=='YES' and eye[('T',i)]!='y'])
json.dump({k+i:m for (k,i),m in eye.items()},open(O+'out/eye_ref.json','w'))
