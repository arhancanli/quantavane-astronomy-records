"""neardots, second program, written apart from measure.py: 'basic' calibration, whole-spectrum fits.
dot = cubic continuum + H-alpha, H-beta, [O III] at one redshift; far = red power law, light cut at the line as in quasars at redshift 5, + line; none = cubic continuum.
usage: second.py FILE.jsonl [...] -> second_out.json"""
import sys,json; sys.path.insert(0,'cal'); import numpy as np
from spec import design
wb=np.arange(404,636,4.); wr=np.arange(644,948,4.); Db=design('bp',wb,'basic'); Dr=design('rp',wr,'basic')
from numpy.linalg import lstsq
def fit(X,y,w): c,*_=lstsq(X*w[:,None],y*w,rcond=None); return c,float(((X@c-y)**2*w**2).sum())
def run(d):
    y=np.dot(d['rp'],Dr); x=wr; wt=np.ones(len(x))
    if d.get('bp'): x=np.r_[wb,wr]; yb=np.dot(d['bp'],Db); y=np.r_[yb,y]
    m=float(np.median(y[(x>700)&(x<930)])); y=y/m; w=np.ones(len(x))
    # weight: ripple of each half after a smooth cubic, lines clipped
    for k in ((x<640),(x>640)):
        if k.sum()>10:
            r=y[k]-np.polyval(np.polyfit(x[k],y[k],3),x[k]); s=1.48*np.median(abs(r-np.median(r))); w[k]=1/max(s,.05)
    u=(x-750)/200; Co=np.c_[np.ones(len(x)),u,u**2,u**3]; G=lambda l,s: np.exp(-.5*((x-l)/s)**2); N=(x[-1]-x[0])/20
    none=fit(Co,y,w)[1]; bd=(1e9,); bf=(1e9,)
    for l in np.arange(680,934,2.):
        z=l/656.5-1; a=[G(486.1*(1+z),10),G(500.0*(1+z),10)] if d.get('bp') or 486.1*(1+z)>650 else []
        for s in (8,10,13,17):
            X=np.c_[(Co,G(l,s),*a)]; c,r=fit(X,y,w)
            if c[4]>0 and r<bd[0]: bd=(r,z,float(c[4]*s*2.507/max(.05,np.polyval([c[3],c[2],c[1],c[0]],(l-750)/200))),float(c[5]*10*2.507/(c[4]*s*2.507)) if a else None,float(c[6]*10*2.507/(c[4]*s*2.507)) if a else None)
            for t in (.6,1,1.6):
                cut=np.where(x>=l,1,np.where(x>.855*l,.25*t,np.where(x>.755*l,.1*t,0))); X=np.c_[cut,cut*u,G(l+3,s)]; c,r=fit(X,y,w)
                if c[2]>0 and r<bf[0]: bf=(r,l,float(c[2]))
    L=lambda r: -.5*N*np.log(r/len(x)); return dict(z=bd[1],lam=656.5*(1+bd[1]),ew=bd[2],hb=bd[3],o3=bd[4],dot_none=float(L(bd[0])-L(none)),dot_far=float(L(bd[0])-L(bf[0])),lya=float(bf[1]),bp=bool(d.get('bp')))
if __name__=='__main__':
    O={}
    for f in sys.argv[1:]:
        for l in open(f):
            d=json.loads(l)
            if d.get('rp'): O[d['source_id']]=run(d)
    json.dump(O,open('second_out.json' if 'controls' not in sys.argv[1] else 'second_controls.json','w')); print('RESULT',len(O))
