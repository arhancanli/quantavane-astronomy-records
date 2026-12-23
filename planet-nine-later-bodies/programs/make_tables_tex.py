"""Table rows of the paper from the files. Run in the release folder: python programs/make_tables_tex.py"""
import csv
B={o['body']:o for o in csv.DictReader(open('tables/bodies.csv'))}; n=lambda s:s.replace(' ','~'); f=lambda x,k:('%.*f'%(k,float(x))).replace('-','$-$'); R=[]
W={'2016 SD106':'from Sep 2021','2017 OF201':'May 2025','2021 DK18':'from Sep 2022','2021 RR205':'from Sep 2022','2023 KQ14':'Apr 2025','2024 FX28':'Dec 2026','2025 LS2':'2025','2018 VM35':'2019 to 2020','2014 WB556':'Jan 2020, Aug 2021'}
def row(b,own=False):
    o=B[b]; a,q,O,v=(o['a_own_fit_au'],o['q_own_fit_au'],o['node_own_fit_deg'],o['varpi_own_fit_deg']) if own else (o['a_au'],o['q_au'],o['node_deg'],o['varpi_deg']); rg=(lambda l,h:'%d to %d'%(l,h) if h>l else '%d'%l)(round(float(o['a_low_au'])),round(float(o['a_high_au']))) if o['a_low_au'] and not own else ''
    return ' & '.join([n(b),f(a,0),rg,f(q,1),f(o['incl_deg'],1),f(O,0),r'\textbf{%s}'%f(v,0) if o['on_2021_side']=='yes' else f(v,0),W.get(b,'2026'),(f(o['factor_for_cluster'],2) if o['factor_for_cluster'] else '--')])+r'\\'
main=[b for b in B if B[b]['group'].startswith('later')]
open('tex/tab_bodies.tex','w').write('\n'.join([row(b) for b in main]+[r'\midrule']+[row(b) for b in ('2014 WB556','2018 VM35')]+[r'\midrule']+[row(b,True) for b in ('2026 BT17','2026 DE92','2026 HZ21')])+'\n')
Q=list(csv.DictReader(open('tables/rubin_2026.csv'))); M='Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split(); d=lambda s:'%d %s %s'%(int(s[8:]),M[int(s[5:7])-1],s[:4])
open('tex/tab_rubin.tex','w').write('\n'.join(' & '.join([n(o['body']),o['arc_days'],o['observations'],f(o['a_au'],0),f(o['q_au'],1),f(o['varpi_deg'],0),('%.0f'%max(1,float(o['varpi_error_estimate_deg'])) if float(o['varpi_error_estimate_deg'])<60 else 'open'),(f(o['varpi_with_archive_positions_deg'],1) or '') if o['varpi_with_archive_positions_deg'] else '',d(o['season_2027_from']),d(o['opposition_2027']),f(o['ra_opposition_deg'],1),f(o['dec_opposition_deg'],1),f(o['magnitude'],1)])+r'\\' for o in Q)+'\n'); print('RESULT tables',len(main),len(Q))
