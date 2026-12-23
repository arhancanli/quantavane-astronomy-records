import re,sys,os
D=os.path.abspath(os.environ.get('WORK','work'))+'/program2/'; a,b,c=(open(D+f).read() for f in('out_a_sealed.txt','out_b_sealed.txt','out_c_controls.txt'))
def ca(tag):
    A=float(re.search(tag+r' cluster parallax mine - published: mean ([+-][\d.]+)',a)[1]); p=re.search(tag+r' published table, same stars: ([+-][\d.]+) \+- ([\d.]+)',a); m=re.search(r'--- DR3 '+tag+r'.*?'+tag+r' MEAN.*?mean +([+-][\d.]+) \+- +([\d.]+)',a,re.S); n=re.search(r'--- DR3 '+tag+r': (\d+) Cepheids in (\d+)',a)
    print(tag,n[1],'stars',n[2],'clusters: cluster parallaxes mine - published',A,'| Cepheid - cluster',m[1],'+-',m[2],'against published',p[1]); return int(n[2]),abs(A)<5,abs(float(m[1])-float(p[1]))<2*float(m[2])
P,Q=ca('PRIMARY'),ca('FULL'); B=re.search(r'DR3 PRIMARY box.*?shift +([+-][\d.]+).*?\+- ([\d.]+)',b); C=re.search(r'CONTROL.*?M (-[\d.]+).*?shift ([+-][\d.]+)',c)
ok=[P[1],P[2],Q[1],Q[2],abs(float(B[1])-3.5)<2*(float(B[2])**2+1.9**2)**.5,abs(float(C[1])+5.915)<.022 and abs(float(C[2])-14)<6]
print('giants',B[1],'+-',B[2],'against +3.5 +- 1.9 | 2021 fit',C[1],C[2],'| pass:',ok); full=re.search(r'--- DR4 PRIMARY: (\d+) Cepheids in (\d+)',a); print('DR4 primary clusters',full[2],'DR3 primary clusters',P[0])
if all(ok) and P[0]>=int(full[2])-1 and sys.argv[1:]==['open']: open(D+'OPENED','w').write('opened after all controls passed\n'); print('OPENED')
