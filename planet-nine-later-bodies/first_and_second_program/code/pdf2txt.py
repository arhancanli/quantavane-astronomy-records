import sys,pypdf
for f in sys.argv[1:]:
    r=pypdf.PdfReader(f); t='\n'.join(f'\n=== p{i+1}\n'+(p.extract_text() or '') for i,p in enumerate(r.pages)); open(f[:-4]+'.txt','w').write(t); print(f,len(r.pages),len(t))
