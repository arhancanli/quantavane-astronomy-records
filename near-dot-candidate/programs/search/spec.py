"""neardots: from Gaia DR4 BP/RP coefficients to flux on a wavelength grid. Own short version of the published recipe (GaiaXPy 3.0.0, files copied from its wheel)."""
import numpy as np, os
from scipy.interpolate import BSpline, CubicSpline
D=os.path.dirname(os.path.abspath(__file__))+'/'; HC=1e9*6.62607015e-34*299792458.0
NAME={'value_added':dict(bp='bp_dr4_v461z-t1.7e-02',rp='rp_dr4_v198u-t4.2e-02'),'basic':dict(bp='bp_dr4_v461z-q15',rp='rp_dr4_v198u-q18')}
_c=np.load(D+'fluxCal_DIOPS-1620_BS_opt_800K_NoErrorCorrection.npz',allow_pickle=False)
def design(band,wl,model='value_added'):
    n=NAME[model][band]; di=np.load(D+n+'_dispersion.npz')['data']; re=np.load(D+n+'_response.npz')['data']; b=np.load(D+n+'_bases.npz')
    inv=b['inverseBasesCoefficients'].reshape(int(b['nBases']),int(b['nInverseBasesCoefficients']))
    k,o,t=conf(band); T=t.reshape(int(len(t)**.5),-1); sp=BSpline(k,np.eye(len(k)-o),o-1,extrapolate=True)
    P=CubicSpline(re[0],di[1],bc_type='natural')(wl); R=CubicSpline(re[0],re[1],bc_type='natural')(wl)
    return (inv@(T@sp(P).T))*(HC/wl/R)
def conf(band):
    p='basisDefinition/spline/%sConfig/'%band; return _c[p+'knots'],int(_c[p+'order']),_c[p+'transformationMatrix']
if __name__=='__main__':
    for x in _c.files: print(x,_c[x].shape, str(_c[x])[:70] if _c[x].size<5 else '')
