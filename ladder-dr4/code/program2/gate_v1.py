import re,sys,os
D=os.path.abspath(os.environ.get('WORK','work'))+'/program2/'; a,b,c=(open(D+f).read() for f in('out_a_sealed.txt','out_b_sealed.txt','out_c_controls.txt'))
A=float(re.search(r'mine - published: mean ([+-][\d.]+)',a)[1]); p=re.search(r'published table, same stars: ([+-][\d.]+) \+- ([\d.]+)',a); m=re.search(r'--- DR3.*?PRIMARY all.*?mean +([+-][\d.]+) \+- +([\d.]+)',a,re.S); B=re.search(r'DR3 PRIMARY box.*?shift +([+-][\d.]+).*?\+- ([\d.]+)',b); C=re.search(r'CONTROL.*?M (-[\d.]+).*?shift ([+-][\d.]+)',c)
ok=[abs(A)<5,abs(float(m[1])-float(p[1]))<2*float(m[2]),abs(float(B[1])-3.5)<2*(float(B[2])**2+1.9**2)**.5,abs(float(C[1])+5.915)<.022 and abs(float(C[2])-14)<6]
print('controls: cluster parallaxes',A,'| Cepheid - cluster',m[1],'against',p[1],'| giants',B[1],'+-',B[2],'| 2021 fit',C[1],C[2],'| pass:',ok)
if all(ok) and sys.argv[1:]==['open']: open(D+'OPENED','w').write('opened after all controls passed\n'); print('OPENED')
