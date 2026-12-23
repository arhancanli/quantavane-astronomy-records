"""How to test another model of dark energy against the 3,010 light curves with 20 free zero points, in a few lines. python use_compressed.py
chi2(model) = c - 2 x.b + x.F.x, where x = 5 log10(D/Dref) at 33 nodes of ln(1+z) between z = 0 and 2.4 and D is the comoving distance in a flat universe. The overall scale of D (that is, H0) drops out."""
import os,csv,numpy as np
f=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'tables','compressed_likelihood_codes.csv'); a=np.array([[float(x) for x in r] for r in list(csv.reader(open(f)))[1:]])
u,Dref,b,F=a[:,1],a[:,2],a[:,3],a[:,4:]; c=2664.2033297938397; Href=68.0
def chi2(D,H0):
    x=np.empty(33); x[1:]=5*np.log10(D[1:]/Dref[1:]); x[0]=5*np.log10(Href/H0); return c-2*x@b+x@F@x   # node 0: limit z -> 0 of the ratio
def distance(Om,w0=-1.,wa=0.,H0=68.,n=4001):   # flat, without radiation
    v=np.linspace(0,u[-1],n); z=np.expm1(v); E=np.sqrt(Om*(1+z)**3+(1-Om)*(1+z)**(3*(1+w0+wa))*np.exp(-3*wa*z/(1+z))); y=(1+z)/E*299792.458/H0; return np.interp(u,v,np.r_[0,np.cumsum((y[1:]+y[:-1])/2*np.diff(v))])
if __name__=='__main__':
    print('constant dark energy, matter 0.30: chi2 = %.2f; with another H0: %.2f'%(chi2(distance(.3),68.),chi2(distance(.3,H0=74.),74.)))
    g=np.arange(.2,.42,.002); q=np.array([chi2(distance(o),68.) for o in g]); w=np.exp(-.5*(q-q.min())); w/=w.sum(); m=w@g; print('constant dark energy: smallest chi2 %.2f at matter %.3f; matter = %.3f +- %.3f from the supernovae alone'%(q.min(),g[q.argmin()],m,np.sqrt(w@(g-m)**2)))
    print('w0 -0.55, wa -1.27, matter 0.34: chi2 = %.2f'%chi2(distance(.34,-.55,-1.27),68.))
