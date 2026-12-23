"""Numbers for the note: share with interval, Foustoul subset, loudest ten, gravitational waves. usage: bhp_extra.py G|GZ"""
import sys,json,csv,re,numpy as np; sys.path.insert(0,'code'); USE=sys.argv[1]; SX='' if USE=='GZ' else '_'+USE; sys.argv=['x','none']; import bhp_core as c, bhp_eval as ev
from scipy.stats import truncnorm,norm
o=json.load(open('data/open_out%s.json'%SX)); g=json.load(open('data/gate%s.json'%SX)); k='drawn'+USE; F=o[k]['F']; s=np.hypot(max(o[k]['boot'],o[k]['n1w']),abs(F)*g['response']['spread']/g['response']['mean']); r=g['response']['mean']; m,sd=F/r,s/r
tn=truncnorm((0-m)/sd,(1-m)/sd,m,sd); print('share = %.2f +- %.2f; one-sided 95 percent %.3f; with share >= 0 (flat prior) 95 percent below %.3f, 50 percent %.3f'%(m,sd,m+1.645*sd,tn.ppf(.95),tn.ppf(.5))); up=tn.ppf(.95)
B={int(n):v for n,v in json.load(open('data/mix_open%s.json'%SX))['lnB'].items()}; b=np.array(list(B.values())); print('single objects',len(b),'| excluded as clocks of the published size (factor below 1/20):',(b<-np.log(20)).sum(),'(below 1/100: %d)'%(b<-np.log(100)).sum(),'| factor above 10:',(b>np.log(10)).sum(),'above 20:',(b>np.log(20)).sum())
J={int(x['cand_id'][4:]):x['foustoul2025_status'] for x in csv.DictReader(open('data/other_records/jadamba/gaia-dr4-periodic-quasars-1.0.1/data/candidates.csv')) if x['sample']=='Graham2015'}; keep=[n for n in J if J[n].startswith('consistent')]
R,_=ev.rows('G',use=USE); rng=np.random.default_rng(3)
for nm,f in (('Foustoul kept',lambda n:n in keep),('others',lambda n:n not in keep)): ev.summ([x for x in R if f(x[0]+1)],nm,rng)
print('Foustoul kept: excluded %d of %d'%(sum(B[n]<-np.log(20) for n in keep if n in B),len(keep)))
L10={99:1.644,28:.718,77:.698,27:.698,65:.679,98:.608,48:.544,74:.515,94:.515,16:.474}
print('loudest ten of Sesana+2018:',[(n,ev.E[n]['name'][:16],'factor %.2g'%np.exp(B[n]) if n in B else 'no') for n in L10],'excluded',sum(B.get(n,0)<-np.log(20) for n in L10))
for nm,la in (('CRTS, masses corrected, incompleteness corrected (low, mid, high)',(-14.97,-14.82,-14.60)),('CRTS, masses at face value, not corrected for incompleteness',(-14.45,-14.32,-14.11))):
    A=[10**x for x in la]; print(nm,'A = '+', '.join('%.1e'%x for x in A),'| part of the measured power (2.4e-15) if all are real: '+', '.join('%.2f'%((x/2.4e-15)**2) for x in A),'| at the upper limit of the share: '+', '.join('%.3f'%(up*(x/2.4e-15)**2) for x in A))
