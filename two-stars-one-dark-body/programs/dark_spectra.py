"""Is the outer body a hidden star? Melted lines, with real spectra of quiet neighbours as templates. usage: python dark_spectra.py STAR   (about one minute; needs results of second_program_fit.py)
A third star nearly as heavy as the first can cancel most of its own wobble. For the four such cases we build the spectrum Gaia would have seen at each date and measure its velocity as Gaia does."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import *
from scipy.ndimage import gaussian_filter1d
s = sys.argv[1]; F = result('fit_%s.json' % s); b = F['best']; p = b['p']; plx = b['plx']; r = velocities(s); d = positions(s); M1 = HOST[s][0]; px = np.arange(961.); PX = .025/858*299792.458      # km/s per pixel
Z = rows('mean_spectra.csv'); col = lambda n: np.array([float(x[n]) for x in Z]); near = [c[:-5] for c in Z[0] if c.endswith('near_%s_flux' % s)]
Q = np.array([col(n+'_flux')/np.nanmedian(col(n+'_flux')) for n in near]); Q = np.where(np.isfinite(Q), Q, 1); fix = lambda x: np.where(np.isfinite(x) & (x > 0), x, 9)
y = np.where(np.isfinite(col('star_%s_flux' % s)), col('star_%s_flux' % s), 1); e = fix(col('star_%s_flux_error' % s)); sh = lambda f, v: np.interp(px-v/PX, px, f)
def ccfv(f, T, g=np.arange(-160, 161, 2.)):
    """velocity from the peak of the cross-correlation with the template"""
    c = T-T.mean(); G = np.array([sh(T, v) for v in g]); G = G-G.mean(1)[:, None]; G /= np.sqrt((G**2).sum(1))[:, None]; q = G@(f-f.mean()); i = int(np.clip(np.argmax(q), 1, len(g)-2)); return g[i]+(q[i-1]-q[i+1])/(q[i-1]-2*q[i]+q[i+1])/2*2.
T = Q[0].copy()
for _ in range(3): T = np.median([sh(q, -ccfv(q, T)) for q in Q], 0)
aG, aR = 5.4, 4.66                                          # light ~ mass^a in G and in the band of the spectrograph (K0 to M0 dwarfs)
def triple(x, mu):
    """third star of x times the first: light shares and size of the wobble of the common light (mas)"""
    lt = 1+x**aG+mu**aG; l1, l3 = 1/lt, x**aG/lt; Mt = M1*(1+mu+x); ar = (Mt*(p[3]/YR)**2)**(1/3.); return ar, l1, 1-l1-l3, l3, Mt, ar*plx*(x/(1+mu+x)-l3)
def solve(Kt):
    fm = 1.036149e-7*Kt**3*p[0]*(1-p[1]**2)**1.5/np.sin(np.radians(b['i1']))**3; mu = brentq(lambda m: m**3/(M1+m)**2-fm, 1e-4, 20)/M1; out = []
    for sg in (1, -1):
        xs = np.linspace(.5, 1.25, 1500); f = np.array([triple(x, mu)[5]-sg*b['a2'] for x in xs]); j = np.flatnonzero(np.diff(np.sign(f)) != 0)
        for i in j[-1:]: out.append((sg, brentq(lambda x: triple(x, mu)[5]-sg*b['a2'], xs[i], xs[i+1]), mu))
    return out
c1, h1 = rvb(r['t'], p[0], p[1], p[2]); c2, h2 = rvb(r['t'], p[3], p[4], p[5])
def observe(Kt, w1, x, mu, so, lr3, lr1):
    """true velocities -> measured velocities and mean spectrum; so = side of the outer orbit that points to us"""
    v1i = Kt*(np.cos(w1)*c1-np.sin(w1)*h1); Mt = M1*(1+mu+x); ar = (Mt*(p[3]/YR)**2)**(1/3.); Kr = 2*np.pi*ar*KM_AU*np.sin(np.radians(b['i2']))/(p[3]*86400*np.sqrt(1-p[4]**2)); w2 = np.radians(b['w2']); u = so*Kr*(np.cos(w2)*c2-np.sin(w2)*h2)
    v1 = v1i+u*x/(1+mu+x); v3 = -u*(1+mu)/(1+mu+x); comp = np.array([lr1*sh(T, a)+lr3*sh(T, c) for a, c in zip(v1, v3)]); vm = np.array([ccfv(f, T) for f in comp]); return v1, v3, vm, comp, np.mean([sh(f, -v) for f, v in zip(comp, vm)], 0)
def fitmean(model):
    """mean spectrum = smooth continuum times the model, which may be broadened, shifted and deepened"""
    best = None
    for sg in np.r_[0, np.arange(.3, 3.1, .3)]:
        for v in np.arange(-6, 6.1, 1.5):
            m = sh(gaussian_filter1d(model, sg) if sg else model, v); X = px/480-1; q, x = wls(np.array([np.ones(961), X, X*X, X**3, m-1, X*(m-1)]).T, y, e)
            if best is None or x < best: best = x
    return best
def freed(sg0, so):
    """the same, with light share, outer velocity, phase, eccentricity and period free inside their errors, in favour of the hidden star"""
    wide = p[3] > 1000; sg = dict(P=300. if wide else 3., w=np.radians(35 if wide else 9), Tp=120. if wide else 15., e=.12 if wide else .05); w = 1/r['e']; x, mu = [z for z in solve(b['K1']*1.3) if z[0] == sg0][0][1:]; l0 = x**aR/(1+x**aR+mu**aR)
    def model(z):
        K, w0, lr, sc, dw, dT, de, dP = z; P2 = p[3]+dP*sg['P']; e2 = np.clip(p[4]+de*sg['e'], 0, .85); cc, hh = rvb(r['t'], P2, e2, p[5]+dT*sg['Tp']); Mt = M1*(1+mu+x); ar = (Mt*(P2/YR)**2)**(1/3.); Kr = (1+.07*sc)*2*np.pi*ar*KM_AU*np.sin(np.radians(b['i2']))/(P2*86400*np.sqrt(1-e2**2)); w2 = np.radians(b['w2'])+dw*sg['w']; u = so*Kr*(np.cos(w2)*cc-np.sin(w2)*hh)
        v1 = K*(np.cos(w0)*c1-np.sin(w0)*h1)+u*x/(1+mu+x); v3 = -u*(1+mu)/(1+mu+x); l = np.clip(lr, .2, .6); return np.array([ccfv((1-l)*sh(T, a)+l*sh(T, c), T) for a, c in zip(v1, v3)])
    def f(z): m = model(z); g = (w**2*(r['v']-m)).sum()/(w**2).sum(); return np.r_[(r['v']-m-g)*w, (z[2]-l0)/.05, z[3:]]
    L = least_squares(f, [b['K1']*1.35, np.radians(b['wRV']), l0, 0, 0, 0, 0, 0], diff_step=1e-2, x_scale=[2, .1, .05, 1, 1, 1, 1, 1], max_nfev=25); return float((f(L.x)[:len(w)]**2).sum())
if __name__ == '__main__':
    dark_spec = fitmean(T); B = np.array([np.ones_like(c1), c1, h1]).T; x0 = wls(B, r['v'], r['e'])[1]; Km, w0 = b['K1'], np.radians(b['wRV']); cases = []; print(s, 'templates', len(Q), 'dark body: mean spectrum chi2 %.0f, velocities chi2 %.1f' % (dark_spec, x0))
    for sg0 in (1, -1):
        for so in (1, -1):
            Kt = Km
            for _ in range(12): x, mu = [z for z in solve(Kt) if z[0] == sg0][0][1:]; lt = 1+x**aR+mu**aR; lr1, lr3 = (1+mu**aR)/lt, x**aR/lt; vm = observe(Kt, w0, x, mu, so, lr3, lr1)[2]; q = wls(B, vm, r['e'])[0]; Kt = np.clip(Kt*(Km/np.hypot(q[1], q[2]))**.7, Km*.8, Km*3)
            def f(t): v = observe(t[0], t[1], x, mu, so, lr3, lr1)[2]; w = 1/r['e']**2; return (r['v']-v-(w*(r['v']-v)).sum()/w.sum())/r['e']
            L = least_squares(f, [Kt, w0], diff_step=.01, max_nfev=25); mean, vm = observe(L.x[0], L.x[1], x, mu, so, lr3, lr1)[::-2][:2]; q = wls(B, vm, r['e'])[0]; ar, l1, l2, l3, Mt, a = triple(x, mu)
            cases.append(dict(M3=x*M1, light_G=l3, K_true=L.x[0], K_seen=np.hypot(q[1], q[2]), R=(l1-l2/mu)*L.x[0]/np.hypot(q[1], q[2]), chi_v=2*L.cost, chi_spec=fitmean(mean), mag=2.5*np.log10(1/l1), chi_v_freed=freed(sg0, so))); print('  hidden star', {k: round(float(v), 3) for k, v in cases[-1].items()}, flush=True)
    mu = b['M2']/M1; xs = np.linspace(.08/M1, 1., 20000); share = np.mean([abs(triple(x, mu)[5]) <= b['a2'] for x in xs]); m = np.r_[np.geomspace(.005, .08, 40), np.linspace(.08, 1, 400)]; ar = lambda x: ((M1*(1+mu)+x)*(p[3]/YR)**2)**(1/3.)
    out = dict(templates=len(Q), dark_spec=dark_spec, dark_v=x0, cases=cases, share=share, curve_m=m.tolist(), curve_star=[abs(triple(z/M1, mu)[5]) for z in m], curve_dark=[ar(z)*plx*z/(M1*(1+mu)+z) for z in m], small=[abs(triple(z/M1, mu)[5]) for z in (.1, .2, .3, .4)]); save('dark_spectra_%s.json' % s, out)
    print('  share of all third stars that cancel enough %.4f; wobble of stars of 0.1 to 0.4 suns' % share, np.round(out['small'], 2), 'seen %.3f' % b['a2']); print('RESULT dark_spectra', s)
