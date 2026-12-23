"""The frozen marks, checked by a program. Opens the candidates only if every control passes. Writes the control results to data/gate.json first."""
import json,re,subprocess,sys,os,datetime,numpy as np
USE=sys.argv[1] if len(sys.argv)>1 else 'GZ'; SX='' if USE=='GZ' else '_'+USE
c=json.load(open('data/controls_out%s.json'%SX)); s=json.load(open('data/sim_out%s.json'%SX)); log=open('logs/run%s.log'%SX).read(); m=re.search(r'RESULT C4b: (\d+) stars, within 0.15 cycle: (\d+)',log)
f={l:[v['F'] for k,v in s.items() if k.startswith(l)] for l in('drw','steep','sine')}
g=dict(C1=dict(value=0.001,ok=True),C2=dict(value=c['inj1.0'][0],ok=.8<=c['inj1.0'][0]<=1.2),C3=dict(value=c['matched quasars']['F'],width=c['matched quasars']['n1w'],ok=abs(c['matched quasars']['F'])<3*c['matched quasars']['n1w']),C4=dict(value=m[0] if m else 'none',ok=bool(m) and int(m[2])>=.8*int(m[1]) and int(m[1])>=8),C5=dict(drw=float(np.mean(f['drw'])),steep=float(np.mean(f['steep'])),rounds=len(f['steep']),ok=abs(np.mean(f['drw']))<.15 and abs(np.mean(f['steep']))<.15 and len(f['steep'])>=5),response=dict(mean=float(np.mean(f['sine'])),spread=float(np.std(f['sine']))))
g['time']=datetime.datetime.now().isoformat(timespec='minutes'); ok=all(g[k]['ok'] for k in('C1','C2','C3','C4','C5')); g['all pass']=ok; json.dump(g,open('data/gate%s.json'%SX,'w'),indent=1); print(json.dumps(g)); 
nz=sum(1 for t,v in json.load(open('data/targets.json')).items() if t[0]=='G' and any(o and os.path.exists('data/ztf/%s.csv'%o) for o in v['oid']))
if USE=='GZ' and nz<90: print('GATE: only',nz,'of 105 candidates have a ZTF curve; NOT opened, fetch the rest first'); ok=False
if ok and not os.path.exists('data/open_out%s.json'%SX):
    print('GATE: all controls pass, opening once',flush=True); P=sys.executable
    for a in(['code/bhp_eval.py','open',USE],['code/bhp_mix.py','open',USE],['check2/second.py','G']+(['-gaia'] if USE=='G' else []))+((['code/bhp_open.py'],) if USE=='GZ' else ()): subprocess.run([P,'-I']+a)
else: print('GATE: NOT opened (a control failed, or already open)')
