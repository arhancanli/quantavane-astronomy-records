"""Is the system brighter than one star of its colour and metal content? usage: python dark_brightness.py   (seconds)
All magnitudes are catalogue means. G and BP-RP of star and comparison stars come from the same Gaia release: DR4 for G, DR3 where the comparison list with 2MASS is used. No epoch fluxes are turned into magnitudes."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ts_core import *
f = lambda r, k: float(r[k]) if r[k] else np.nan
R = rows('comparison_stars_dr4.csv'); A = lambda R, k: np.array([f(r, k) for r in R]); G = A(R, 'phot_g_mean_mag')+5*np.log10(A(R, 'parallax')/100); C, Z = A(R, 'bp_rp'), A(R, 'mh'); ok = np.isfinite(G+C+Z) & (abs(Z) < .6) & (A(R, 'rvs_spec_sig_to_noise') > 40) & (G > 5) & (G < 8.5); G, C, Z = G[ok], C[ok], Z[ok]
def line(c0, w=.06):
    k = abs(C-c0) < w
    for _ in range(8): q = np.linalg.lstsq(np.c_[np.ones(k.sum()), C[k]-c0, Z[k]], G[k], rcond=None)[0]; r = G-(np.c_[np.ones(len(C)), C-c0, Z]@q); s = 1.4826*np.median(abs(r[k])); k = (abs(C-c0) < w) & (r < 2.0*s+.02) & (r > -2.0*s)
    return q, s, int(k.sum())
R2 = rows('comparison_stars_dr3_2mass.csv'); mu2 = 5*np.log10(A(R2, 'parallax')/100); C2, G2 = A(R2, 'bp_rp'), A(R2, 'phot_g_mean_mag'); g2 = np.array([r['ph_qual'][2] == 'A' for r in R2]) & np.isfinite(A(R2, 'ks_m')+C2)
V = {(r['table'], r['source_id'], r['column']): r['value'] for r in rows('gaia_archive_rows.csv')}; out = {}
for s, red in ((S1, (0, .09)), (S2, (0, .04))):
    g = lambda t, c: float(V[(t, s, c)]); c, m, plx = g('gaiadr4.gaia_source', 'bp_rp'), g('gaiadr4.gaia_source', 'phot_g_mean_mag'), result('fit_%s.json' % s)['best']['plx']; o = {}; own = g('gaiadr4.gaia_source', 'mh'); cal = g('gaiadr4.ap_rvs', 'mh_gspspec_calib'); xp = g('gaiadr4.ap_xp', 'ebpminrp_gspphot')
    def exc(E, z): q, sg, n = line(c-E); return q[0]+q[2]*z-(m+5*np.log10(plx/100)-2.0*E), sg, n, q[2]                # extinction in G about twice the reddening
    grid = [exc(E, z)[0] for E in red for z in (own, cal)]; o.update(G_main=exc(0, own)[0], G_low=min(grid), G_high=max(grid), G_no_metal=exc(0, 0)[0], G_xp_red=exc(xp, own)[0], scatter=[exc(E, own)[1] for E in red], n=exc(0, own)[2], slope=exc(0, own)[3], mh=(own, cal), reddening=red, reddening_xp=xp)
    c3 = g('gaiadr3.gaia_source', 'bp_rp'); g3 = g('gaiadr3.gaia_source', 'phot_g_mean_mag'); k = g2 & (abs(C2-c3) < .05)
    for nm in ('j_m', 'h_m', 'ks_m'):
        x = g('gaiadr1.tmass_original_valid', nm); v = (A(R2, nm)+mu2)[k]; b = np.polyfit(C2[k]-c3, v, 1); r = v-np.polyval(b, C2[k]-c3)
        for _ in range(6): j = abs(r-np.median(r)) < 2.2*1.4826*np.median(abs(r-np.median(r))); b = np.polyfit((C2[k]-c3)[j], v[j], 1); r = v-np.polyval(b, C2[k]-c3)
        o[nm] = (b[1]-x-5*np.log10(plx/100), 1.4826*np.median(abs(r[j])))
    o['Ks_W1'] = g('gaiadr1.tmass_original_valid', 'ks_m')-g('gaiadr1.allwise_original_valid', 'w1mpro'); F = g('gaiadr4.gaia_source', 'phot_g_mean_flux'); o['G_from_flux'] = 25.6237-2.5*np.log10(F); o['G'] = m; out[s] = o; print(s, {k: np.round(v, 3).tolist() for k, v in o.items()})
save('dark_brightness.json', out); print('RESULT dark_brightness')
