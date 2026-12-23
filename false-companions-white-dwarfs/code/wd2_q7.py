import sys; sys.path.insert(0,'.'); from wd2_schema import run; from wd2_get import J,tab
lo="sqrt(o.pmra*o.pmra+o.pmdec*o.pmdec)*o.parallax between 2445 and 9780"
for n,t,c,_ in J:
    if n in('mul','mul_supp'): run('dr4_low_'+n,tab(t,c,lo),50000,280)
for t in ('bh_two_body_orbit','resolved_pair_orbit'): run('dr4_'+t,"select source_id,parallax,pmra,pmdec,rv_used_in_astrometry from gaiadr4.%s where sqrt(pmra*pmra+pmdec*pmdec)*parallax*abs(rv_used_in_astrometry)>1.467e6"%t,5000,200)
print('RESULT q7')
