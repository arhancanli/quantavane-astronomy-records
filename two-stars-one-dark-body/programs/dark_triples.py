"""Artificial triples at the dates, scan angles and errors of the real star, put through the same tests. usage: python dark_triples.py STAR   (about one minute)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dark_spectra as H; from ts_core import *
s = sys.argv[1]; Nn = 40; rng = np.random.default_rng(7); b, p, r, d, M1, plx = H.b, H.p, H.r, H.d, H.M1, H.plx; SIGB = .09      # scatter of the main sequence (mag)
def fitall(w, v):
    lim = lambda q: np.array([q[0], np.clip(q[1], 0, .8), q[2], np.clip(q[3], 200, 3e4), np.clip(q[4], 0, .9), q[5]])
    def parts(q): q = lim(q); D = np.c_[base(d), orb(d, *q[:3]), orb(d, *q[3:])]; c, h = rvb(r['t'], *q[:3]); return D, np.array([np.ones_like(c), c, h]).T
    def g(q): D, E = parts(q); return np.r_[(w-D@wls(D, w, d['s'])[0])/d['s'], (v-E@wls(E, v, r['e'])[0])/r['e']]
    q = lim(least_squares(g, p, x_scale=[1e-3, .05, .5, 30, .05, 30], max_nfev=40).x); D, E = parts(q); a, x = wls(D, w, d['s']); k, xv = wls(E, v, r['e']); return q, a, k, xv
def sim(kind, M3, so):
    mu = b['M2']/M1; x = M3/M1; lt = 1+mu**H.aG+(x**H.aG if kind == 'star' else .01 if kind == 'wd' else 0); l1, l2 = 1/lt, mu**H.aG/lt; l3 = 1-l1-l2; lR = 1+mu**H.aR+(x**H.aR if kind == 'star' else .005 if kind == 'wd' else 0); lr1, lr3 = (1+mu**H.aR)/lR, 1-(1+mu**H.aR)/lR
    Mt = M1*(1+mu+x); ar = (Mt*(p[3]/YR)**2)**(1/3.); a2 = ar*plx*(x/(1+mu+x)-l3); Kt = b['K1']/(1-.75*lr3); w0 = np.radians(b['wRV']); a1 = Kt*p[0]*86400*np.sqrt(1-p[1]**2)/(2*np.pi)/KM_AU/np.sin(np.radians(b['i1']))*plx*(l1-l2/mu)
    w = plx*d['f']+orb(d, *p[:3])@thiele(a1, b['i1'], b['wRV'], b['Om1'])+orb(d, *p[3:6])@thiele(a2, b['i2'], b['w2'], b['Om2'])+rng.normal(size=len(d['t']))*d['s']; vm = H.observe(Kt, w0, x, mu, so, lr3, lr1)[2]; return w, vm+rng.normal(size=len(vm))*r['e'], 2.5*np.log10(1/l1)
def judge(w, v, exc):
    """which of the four tests says: not a dark light-weight body"""
    q, a, k, xv = fitall(w, v); a1, i1 = campbell(a[5:9])[:2]; a2 = campbell(a[9:13])[0]; R_ = a1/(np.hypot(k[1], k[2])*q[0]*86400*np.sqrt(1-q[1]**2)/(2*np.pi)/KM_AU/np.sin(np.radians(max(i1, 20)))*a[4]); m3 = dark(a2, q[3], a[4], b['Mb'])*MJ; e = exc+rng.normal()*SIGB; zv = np.sqrt(2*xv)-np.sqrt(2*(len(v)-6)-1)
    return m3, zv, [n for n, f in (('mass', m3 > 80), ('velocity', zv > 3), ('inner', abs(R_-1+(b['M2']/M1)**(H.aG-1)) > 3*np.hypot(.05, .08)), ('light', e > .35)) if f]
tw = {sg: [z for z in H.solve(b['K1']*1.35) if z[0] == sg][0][1]*M1 for sg in (1, -1)}
KINDS = [('dark body, 11 Jupiter masses', 'dark', .0105), ('dark body, 25 Jupiter masses', 'dark', .0239), ('dark body, 60 Jupiter masses', 'dark', .0573), ('red dwarf, 0.1 suns', 'star', .1), ('red dwarf, 0.2 suns', 'star', .2), ('red dwarf, 0.3 suns', 'star', .3), ('red dwarf, 0.4 suns', 'star', .4), ('white dwarf, 0.6 suns', 'wd', .6)]+[('hidden twin, %s branch' % n, 'twin', tw[g]) for n, g in (('upper', 1), ('lower', -1))]
out = []
for nm, kind, m in KINDS:
    J = [judge(*sim('star' if kind == 'twin' else kind, m*(1+rng.normal()*.004 if kind == 'twin' else 1), rng.choice([1, -1]))) for _ in range(Nn)]; W = [w for j in J for w in j[2]]
    out.append(dict(kind=nm, suns=m, tried=Nn, called_dark=sum(not j[2] for j in J), mass_seen=float(np.median([j[0] for j in J])), velocity_excess=float(np.median([j[1] for j in J])), struck={k: W.count(k) for k in ('mass', 'velocity', 'inner', 'light')})); print(s, out[-1], flush=True)
j = judge(d['w'], r['v'], 0); print('  the real star: mass %.1f, velocity excess %.1f sigma' % j[:2], [k for k in j[2] if k != 'light']); save('dark_triples_%s.json' % s, dict(kinds=out, real=j[:2])); print('RESULT dark_triples', s)
