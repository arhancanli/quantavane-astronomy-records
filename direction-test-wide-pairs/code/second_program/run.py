# second program on the released table: python3 run.py
from estimator import *
Z=np.array([0,0,1.]);W=load('wide');rng=np.random.default_rng(11);sets=[prep(iso(W,rng),.6,13) for _ in range(8)];d,e=tmpl('Ubth',0),tmpl('Ubth',1);cal=dict(speed=.768,direction=.832)      # factors from its own artificial skies, 27% hidden companions
import json;cal=json.load(open(O+'calibration.json'));print('wide pairs',len(sets[0]['z']));R={}
for lab,ax in (('no pole term',lambda q:[q['g']]),('pole term free',lambda q:[q['g'],Z])):
    a=[speed(q,ax(q),d) for q in sets];b=[direc(q,ax(q),e) for q in sets];x=np.array([np.mean([t[0][0] for t in a])/cal['speed'],np.mean([t[0][0] for t in b])/cal['direction']]);s=np.array([np.mean([t[1][0,0] for t in a])**.5/cal['speed'],np.mean([t[1][0,0] for t in b])**.5/cal['direction']])
    w=s**-2;A,E=(x*w).sum()/w.sum(),w.sum()**-.5;R[lab]=[x.tolist(),s.tolist(),A,E];print(f'{lab:15s} speed {x[0]:+.2f}+-{s[0]:.2f}  direction {x[1]:+.2f}+-{s[1]:.2f}  both {A:+.2f}+-{E:.2f}  ({A/E:+.1f} from Newton, {(1-A)/E:.1f} from QUMOND)')
rms=np.sqrt(np.mean(d(sets[0]['u'])**2));c=lambda u:rms+0*u
for n in ('control','close'): q=prep(load(n),0,.45);b,C=speed(q,[q['g']],c);b2,C2=speed(q,[q['g'],Z],c);R[n]=[len(q['z']),b[0],C[0,0]**.5,b2[0],C2[0,0]**.5];print(f'{n} pairs {len(q["z"])}: speed channel, raw, no pole {b[0]:+.2f}+-{C[0,0]**.5:.2f}, pole free {b2[0]:+.2f}+-{C2[0,0]**.5:.2f}')
json.dump(R,open(O+'../../out/second_on_table.json','w'),indent=1)
