import csv,json,os,numpy as np
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; EV=json.load(open(E+'data/ev.json')); r=[x for x in csv.DictReader(open(E+'data/rival/x17/results/v17_by_event.csv')) if x['excluded']=='False']
for s in '+-':
    a=np.array([float(x['p']) for x in r if x['sign']==s and x['event'] in EV]); b=np.array([float(x['p']) for x in r if x['sign']==s and x['event'] not in EV]); print('older search, sign',s,'p of the events we use: median %.2f (n %d); of the events we do not use: median %.2f (n %d), lowest %.2f'%(np.median(a),len(a),np.median(b),len(b),b.min()))
res=json.load(open(E+'data/result.json')); a=res['int+']['pe']; b=res['int-']['pe']; from scipy.stats import kstest; print('KS of 42 p-values against flat: + %.2f, - %.2f'%(kstest(list(a.values()),'uniform')[1],kstest(list(b.values()),'uniform')[1]))
p=.2712; print('older limit in CLs form: needs P(T<=T_obs|A)=%.3f instead of 0.10'%(.1*(1-p)))
