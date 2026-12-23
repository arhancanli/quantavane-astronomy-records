"""program 2: the step from DR3 to DR4 galaxy by galaxy, and the number M for four samples. Writes data/steps_program2.json"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_steps.py
import io,contextlib,json
def go(drop):
    sys.argv=['x','P','0']+(['drop='+drop] if drop else []); g={'__file__':os.path.abspath('code/satplane_second.py')}
    with contextlib.redirect_stdout(io.StringIO()): exec(open('code/satplane_second.py').read(),g)
    return g
g=go(''); d=dict(repaired=float(g['M']),single=[[float(g['LW'](g['lw'],s.g4-s.g3)),s.key] for s in g['fa']],names={x['key']:x['name'] for x in json.load(open('data/sample_dr3.json'))},n=len(g['fa']))
d['first']=float(go('bootes_5,draco_3,bootes_6,leo_minor_1')['M']); d['without']=float(go('bootes_5,leo_4,pegasus_4')['M']); d['main']=float(go('delve_2')['M']); d['without_bootes']=float(go('bootes_5')['M']); d['without_two']=float(go('leo_4,pegasus_4')['M'])
json.dump(d,open('data/steps_program2.json','w'),indent=0); print({k:round(v,2) for k,v in d.items() if isinstance(v,float)},'RESULT steps',d['n'])
