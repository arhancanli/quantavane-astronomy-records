import os,json,secrets
p=os.path.abspath(os.environ.get('WORK','work'))+'/program2/.sealed'
if not os.path.exists(p):
    json.dump((secrets.randbelow(80001)/1000-40)/1000,open(p,'w')); os.chmod(p,0o600); print('sealed')
