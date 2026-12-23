import hashlib,json,collections,csv,os,sys
W=os.path.dirname(os.path.abspath(__file__))+'/'
if not os.path.exists(W+'marks_final.txt'):
    s=list(open(W+'marks_pass1.txt').read().strip()); ch={7:'y',12:'y',15:'y',25:'n',39:'y',52:'y',66:'e',73:'y',94:'m',99:'n',100:'y',106:'m',122:'y',123:'e',127:'n',149:'n',150:'n',155:'m',162:'n',165:'y',168:'m',177:'m',179:'m',180:'y',189:'y',194:'n',196:'y',202:'y',206:'y',56:'y'}
    for i,c in ch.items(): s[i-1]=c
    open(W+'marks_final.txt','w').write(''.join(s)+'\n'); h=hashlib.sha256(open(W+'marks_final.txt','rb').read()).hexdigest(); open(W+'marks_final.sha','w').write(h+'  marks_final.txt, hashed before the key was opened\n'); print('marks',collections.Counter(s),h)
assert hashlib.sha256(open(W+'marks_final.txt','rb').read()).hexdigest()==open(W+'marks_final.sha').read().split()[0]
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; K=json.load(open(W+'key3.json')); s=open(W+'marks_final.txt').read().strip(); p1=open(W+'marks_pass1.txt').read().strip()
cat={r['gaia_dr4_source_id']:r for r in csv.DictReader(open(W+'catalogue_v2.csv'))}; g={'y':'clear','e':'clear','m':'m','n':'n'}; out={}
for k in ('scr','shift'): L=[(int(n),K[n][1],s[int(n)-1]) for n in K if K[n][0]==k]; print(k,len(L),collections.Counter(x[2] for x in L),'clear:',[(n,cat.get(i,{}).get('no'),m) for n,i,m in L if m in 'ye'],'| pass 1',collections.Counter(p1[n-1] for n,_,_ in L))
real={K[n][1]:(int(n),s[int(n)-1]) for n in K if K[n][0]=='real'}; L=[(int(n),K[n][1],s[int(n)-1]) for n in K if K[n][0]=='again']; print('repeats alike',sum(g[m]==g[real[i][1]] for _,i,m in L),'of',len(L),[(n,real[i][0],m,real[i][1]) for n,i,m in L if g[m]!=g[real[i][1]]])
for c in 'ABC-': I=[i for i in real if cat.get(i,{}).get('class','-')==c]; print(c,len(I),collections.Counter(real[i][1] for i in I),'not clear:',[(cat.get(i,{}).get('no','none'),cat.get(i,{}).get('tic'),real[i],cat.get(i,{}).get('score_z')) for i in I if real[i][1] not in 'ye'])
json.dump({i:dict(panel=n,mark=m) for i,(n,m) in real.items()},open(W+'look3_result.json','w'),indent=0); print('RESULT look3 key opened',len(real))
