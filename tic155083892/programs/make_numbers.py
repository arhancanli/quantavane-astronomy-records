"""Writes tex/numbers.tex and the two tables of the paper from the csv tables.   python make_numbers.py"""
import csv,os; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T=os.path.join(H,'tables')
rd=lambda n: list(csv.DictReader(open(os.path.join(T,n)))); S={(r['fit'],r['quantity']):r for r in rd('posterior_summary.csv')}; C={r['check']:r for r in rd('checks.csv')}; O=[]
def put(n,v): O.append('\\newcommand{\\%s}{%s}'%(n,v))
def tri(n,fit,q,d):
    r=S[fit,q]; m,a,b=float(r['median']),float(r['minus']),float(r['plus']); put(n,'%.*f'%(d,m)); put(n+'Lo','%.*f'%(d,m-a)); put(n+'Hi','%.*f'%(d,m+b)); put(n+'Er','%.*f'%(d,(a+b)/2)); put(n+'Lll','%.*f'%(d,float(r['low_3sigma']))); put(n+'Hhh','%.*f'%(d,float(r['high_3sigma'])))
for a,f in(('E','ecc'),('C','circ'),('H','heavy')):
    for n,q,d in(('Mass','mass_mjup',0),('Rad','radius_rjup',2),('K','K_km_s',1),('Ecc','eccentricity',2),('Om','omega_deg',0),('Imp','impact',2),('Rat','radius_ratio',4),('Dur','duration_h',2),('Scat','extra_scatter_km_s',1),('Inc','inclination_deg',1),('Den','density_cgs',0),('Ax','a_au',3),('Gam','gamma_km_s',1),('Aor','a_over_rstar',1)): tri(n+a,f,q,d)
    put('Pbd'+a,'%.1f'%(100*float(S[f,'probability_mass_13_to_80']['median']))); put('Pst'+a,'%.1f'%(100*float(S[f,'probability_mass_above_80']['median'])))
p,t=S['ecc','period_d'],S['ecc','transit_time_btjd']; put('Per','%.6f'%float(p['median'])); put('PerEr','%.0f'%(1e6*(float(p['minus'])+float(p['plus']))/2)); put('Tfull','%.4f'%(2457000+float(t['median']))); put('TzEr','%.0f'%(1e4*(float(t['minus'])+float(t['plus']))/2))
put('LnGain','%.0f'%float(S['circ','ln_likelihood_below_free_fit']['median'])); put('RsC','%.2f'%float(S['circ','star_radius_rsun']['median']))
put('NDep',open(os.path.join(H,'tables','deposits_read.txt')).read().split()[0]); put('TwoK','%.0f'%(2*float(S['ecc','K_km_s']['median'])))
open(os.path.join(H,'tex','numbers.tex'),'w').write('\n'.join(O)+'\n')
D=rd('dates_2027.csv'); nm=dict(transit='transit',approach='fastest approach',recession='fastest recession'); L=[]
def row(r): return '%s & %s & %.1f & %s & %s\\\\'%(r['utc'].replace('-','--') if 0 else r['utc'],nm[r['event']],float(r['error_hours']),(r['utc_if_circular'][5:] or '--'),(r['seen_in_the_dark_from'] or 'none')) 
seen=lambda r: r['seen_in_the_dark_from']
J=[r for r in D if r['utc']<'2027-01-20' and (seen(r) or r['event']=='transit' and r['utc']<'2027-01-08')]; M=[r for r in D if r['event']!='transit' and r['utc']>='2027-01-20' and seen(r)][:9]; X=[r for r in D if r['event']=='transit' and seen(r)][:4]
short=lambda s: '; '.join(z.split()[0].replace('LaSilla','La Silla').replace('LaPalma','La Palma').replace('SidingSpring','Siding Spring').replace('MaunaKea','Mauna Kea')+' '+' '.join(z.split()[1:]) for z in s.split('; ')) if s else 'none'
with open(os.path.join(H,'tex','dates.tex'),'w') as f:
    for r in sorted(J+M+X,key=lambda r:r['utc']): f.write('%s & %s & %s & %s & %s\\\\\n'%(r['utc'],nm[r['event']],('%.1f h'%float(r['error_hours'])) if r['event']!='transit' else '%.0f min'%(60*float(r['error_hours'])),r['utc_if_circular'][5:] or '--',short(r['seen_in_the_dark_from'])))
print('RESULT numbers',len(O),'rows of dates',len(J+M+X))
