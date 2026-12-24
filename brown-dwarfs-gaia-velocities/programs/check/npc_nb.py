import sys,csv,io,json,math; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
from npc_vel import IDS,NM,D
S={r['source_id']:r for r in csv.DictReader(open(D+'el_src.csv')) if r['source_id'] in IDS}; out=[]
for s,nm in zip(IDS,NM):
    a=S[s]; r=q(f"select source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a['ra']},{a['dec']},0.00125))",50,3,60)
    if r[:3]=='ERR': print(nm,r[:100]); continue
    for x in csv.DictReader(io.StringIO(r)):
        if x['source_id']==s: continue
        d=3600*math.hypot((float(x['ra'])-float(a['ra']))*math.cos(math.radians(float(a['dec']))),float(x['dec'])-float(a['dec'])); g=float(x['phot_g_mean_mag'] or 99); print(f"{nm:13s} neighbour {x['source_id']} at {d:.2f} arcsec, G {g:.2f} (star {float(a['phot_g_mean_mag']):.2f}), BP-RP {x['bp_rp'][:5]}, parallax {x['parallax'][:6]} (star {a['parallax'][:6]})",flush=True)
print('RESULT neighbours done')
