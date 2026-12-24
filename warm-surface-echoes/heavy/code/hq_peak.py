"""The flagged window of GW231123 in program 2: when is the peak of the plain-merger filter, and what is left without this event. python hq_peak.py"""
import os,sys; F=os.path.join(os.path.dirname(os.path.abspath(__file__)),'hq_prog2.py'); sys.argv=['x','none']; exec(open(F).read().split("if sys.argv[1]=='run':")[0].replace('__file__','F')); FS=M.FS
z=np.load(D+'p2/sealed/GW231123_135430.npz'); t=float(z['trace_t0'])+np.arange(len(z['trace_p']))/FS; print('plain-merger filter: peak %.1f'%float(z['peak']))
J=json.load(open(D+'p2/out/GW231123_135430.json'))
for nm in ('trace_p','trace_m'): a=abs(z[nm]); i=a.argmax(); k=(t>.4); print('echo filter, %s: largest %.1f at %.3f s after the merger; from 0.4 s on: %.1f at %.3f s; first echo expected between %.2f and %.2f s'%(nm,a[i],t[i],a[k].max(),t[k][a[k].argmax()],J['dt_planck']*.67,J['dt_planck']*1.33))
# plain copy filter as a function of time: same steps as echo_map.run, only this one event
import numpy as np
n='GW231123_135430'; keep={}
src=open(q).read(); src=src.replace("pk=float(abs(y['copy'][on+lo:on+Lw]).max())","pk=float(abs(y['copy'][on+lo:on+Lw]).max()); globals().setdefault('KEEP',{})['c']=abs(y['copy'][on+lo:on+Lw]); globals()['KEEP']['lo']=lo; raise SystemExit")
ns={'__name__':'m','__file__':q}; exec(compile(src,q,'exec'),ns); ns['EV']=E; ns['W']=D+'p2/'; ns['post']=post; ns['KG']=M.KG
try: ns['run'](n)
except SystemExit: c=ns['KEEP']['c']; tc=(ns['KEEP']['lo']+np.arange(len(c)))/FS; print('plain copy filter: %.1f at %.3f s; above 5 only between %.3f and %.3f s; from 0.4 s on at most %.1f'%(c.max(),tc[c.argmax()],tc[c>5].min(),tc[c>5].max(),c[tc>.4].max()))
print('RESULT peak')
