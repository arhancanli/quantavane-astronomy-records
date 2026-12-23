"""Every number of the paper that comes from our own programs: a short key, the log file, a pattern, and the number of decimals.
python paper_numbers.py  writes tex/numbers.tex and tables/paper_numbers.csv"""
import re,os,csv
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); A=os.path.join(ROOT,'analysis','')
L=dict(f1='logs/final1.log',f2='logs/final2.log',e1='logs/extra1.log',p1='logs/power1.log',k1='logs/check1.log',k2='logs/check2.log',u1='logs/use_compressed.log',**{'r%d'%i:'third/logs/r%d.log'%i for i in range(1,8)})
T={k:open(A+v).read() for k,v in L.items()}
NUM=r'([-+]?\d+(?:\.\d+)?)'
Z=[]
def add(key,log,pat,dec=2,scale=1,absolute=False,plus=False): Z.append((key,log,pat,dec,scale,absolute,plus))
q=re.escape
# ---- first program: S with the acoustic prior (spa) and with DESI's own prior (desi)
for k,t in (('A','PRIMARY all, telescope by telescope'),('Hoyt','b Hoyt correction'),('old','c DES five-year, old'),('nohst','d no space telescope'),('ppcode','e Pantheon+ alone, telescope by telescope'),('des','half: DES alone'),('rest','half: all others'),('sdss','SDSS '),('snls','SNLS '),('ps1','PS1 '),
            ('pubDov','published Dovekie'),('pubDes','published DES five-year'),('pubPP','published Pantheon+ '),('pubPPH','published Pantheon+ Hoyt'),('pubU','published Union3 '),('pubUU','published Union3.1')):
    add('S1.'+k,'f1',r'(?m)^'+q(t)+r'\s+n .*?S\(spa\) '+NUM,plus=True); add('S1d.'+k,'f1',r'(?m)^'+q(t)+r'\s+n .*?S\(desi\) '+NUM,plus=True)
add('S1.narrow','f1',r'f narrower priors S '+NUM)
add('mock1.const','f1',r'P\(S<=obs\) '+NUM,0,100); add('mock1.change','f1',r'truth changing P\(S<=obs\) '+NUM,1,100)
for k,t in (('A','PRIMARY all, telescope by telescope'),('Dov','published Dovekie'),('PP','published Pantheon+')):
    for c in('spa','desi'): b=r'(?m)^'+q(t)+r'\s+'+c+r'\s+DESI\+CMB\+SN dchi2 '+NUM+' = '; add('dc1.%s.%s'%(k,c),'f1',b,2); add('sg1.%s.%s'%(k,c),'f1',b.replace(NUM,r'[-+.\d]+')+NUM,2)
# ---- second program
add('S2.A','f2','spa PRIMARY program 2 S='+NUM); add('S2d.A','f2','desi PRIMARY program 2 S='+NUM); add('S2.des','f2','DES alone S='+NUM); add('S2.rest','f2','others alone S='+NUM)
# ---- third program
add('S3.A','r2',r'frozen split: 20 survey codes.*with DES spa '+NUM); add('S3d.A','r2',r'frozen split: 20 survey codes.*with DES spa \S+ desi '+NUM); add('S3.rest','r2',r'frozen split: 20 survey codes.*others alone spa '+NUM)
add('S3.des','r2',r'DESCUT DES one .*?DES alone spa '+NUM); add('T3.rest','r2',r'GROUP real telescopes.*others alone spa '+NUM); add('T3.A','r2',r'GROUP real telescopes.*with DES spa '+NUM); add('T3d.A','r2',r'GROUP real telescopes.*with DES spa \S+ desi '+NUM)
for w,t in (('S3','codes'),('T3','real telescopes')):
    for k,n in (('Hoyt','Hoyt'),('old','old DES'),('nohst','no HST'),('ppcode','Pantheon+ alone')): add(w+'.'+k,'r3',r'VARIANTS '+t+r' .*?\| '+q(n)+' spa '+NUM); add(w+'d.'+k,'r3',r'VARIANTS '+t+r' .*?\| '+q(n)+r' spa \S+ desi '+NUM)
    for k,n in (('narrow','w0 -1.5..0.5, wa -2..1'),('box2','w0 -1.25..-0.75, wa -1..1'),('box3','w0 -1.1..-0.9, wa -0.4..0.4'),('noph','no phantom: w0>=-1, w0+wa>=-1'),('g1','Gaussian about -1,0: widths 0.10 0.30'),('g2','Gaussian about -1,0: widths 0.20 0.60'),('g4','Gaussian about -1,0: widths 0.40 1.20')): add(w+'.'+k,'r3',r'PRIOR '+q(n)+r'\s+S codes '+(NUM if w=='S3' else r'\S+ real telescopes '+NUM),2,plus=(k=='noph' and w=='S3'))
add('S3.PSF','r3',r'PS1\+Foundation one zero point:  spa '+NUM); add('S3.PSFH','r3',r'PS1\+Foundation one zero point: .*Hoyt spa '+NUM); add('sg3.PSF','r3',r'PS1\+Foundation with DESI\+CMB dchi2 \S+ = '+NUM); add('sg3.T','r3',r'ALL real telescopes with DESI\+CMB dchi2 \S+ = '+NUM)
add('fitpart','r1',r'S -3\.115 .*best-fit part '+NUM,1); add('widthpart','r1',r'S -3\.115 .*width part '+NUM,1); add('fitpartd','r1',r'S -3\.935 .*best-fit part '+NUM,1); add('widthpartd','r1',r'S -3\.935 .*width part '+NUM,1)
add('fitpart2','r1',r'S -3\.115 .*best-fit part '+NUM); add('widthpart2','r1',r'S -3\.115 .*width part '+NUM)
add('dc3.A','r1',r'S -3\.115 \| dchi2 of the joint fit '+NUM); add('sg3.A','r1',r'S -3\.115 \| dchi2 of the joint fit \S+ \('+NUM); add('dc3.0','r1',r'S -3\.115 .*before '+NUM)
add('chi.const','r1',r'constant '+NUM+r' changing 2690',1); add('chi.change','r1',r'constant 2664\.7 changing '+NUM,1); add('chi.min','r1',r'changing 2690\.2 .*free w0 wa Om '+NUM,1); add('chi.dof','r1',r'changing 2690\.2 \(dof '+NUM,0)
add('lnB0','r1',r'spa nodes .*alone '+NUM); add('lnB0d','r1',r'desi nodes .*alone '+NUM); add('lnBtot','r4',r'\+ supernovae by code '+NUM); add('camb','r1',r'max rel DM 8\.8e-0'+NUM,0)
add('w0.pri','r1',r'spa nodes .*mean w0 wa \['+NUM,2); add('wa.pri','r1',r'spa nodes .*mean w0 wa \[\S+ '+NUM,2)
add('loo','r4',r'LOO codes .*: '+NUM,1); add('looe','r4',r'LOO codes .*\+- '+NUM,1); add('looT','r4',r'LOO real telescopes .*: '+NUM,1); add('looTe','r4',r'LOO real telescopes .*\+- '+NUM,1); add('lotel','r4',r'(?m)^sum '+NUM,2)
add('fullS','r4',r'omega_bc 0\.14280 \+- 0\.00100.*S codes '+NUM,1); add('fullT','r4',r'omega_bc 0\.14280 \+- 0\.00100.*real telescopes '+NUM,1)
for k,t in (('a','alone '),('p',r'\+PP '),('u',r'\+Un3 '),('d',r'\+DES5 ')): add('full.'+k,'r4',r'omega_bc 0\.14280 \+- 0\.00100.*?'+t+NUM,1)
# published numbers brought back (third program) and usual lists
for k,t in (('0','None  None'),('pp','None  pp  '),('un3','None  un3 '),('des5','None  des5'),('dov','None  dov '),('d0','desi  None'),('dpp','desi  pp  '),('dun3','desi  un3 '),('ddes5','desi  des5'),('ddov','desi  dov '),('s0','spa   None'),('sdov','spa   dov '),('spp','spa   pp  ')):
    add('P.'+k,'r1',r'(?m)^'+t+r'\s+dchi2 '+NUM,2); add('Ps.'+k,'r1',r'(?m)^'+t+r'\s+dchi2 \S+ = '+NUM,2)
add('P1.0','k1',r'(?m)^BAO\s+dchi2 '+NUM,2,absolute=True); add('P1.d0','k1',r'(?m)^BAO\+desi\s+dchi2 '+NUM,2,absolute=True); add('P1s.su','k1',r'(?m)^BAO\+spa\+un31\s+dchi2 \S+\s+'+NUM); add('P1.su','k1',r'(?m)^BAO\+spa\+un31\s+dchi2 '+NUM,2,absolute=True); add('P1s.s0','k1',r'(?m)^BAO\+spa\s+dchi2 \S+\s+'+NUM); add('P1.s0','k1',r'(?m)^BAO\+spa\s+dchi2 '+NUM,2,absolute=True)
for k,t in (('pp','pp'),('un3','un3'),('des5','des5'),('dpp','desi\\+pp'),('dun3','desi\\+un3'),('ddes5','desi\\+des5')): add('P1.'+k,'k1',r'(?m)^BAO\+'+t+r'\s+dchi2 '+NUM,2,absolute=True)
for k,t in (('0','BAO '),('d0',r'BAO\+desi '),('pp',r'BAO\+pp '),('un3',r'BAO\+un3 '),('des5',r'BAO\+des5 '),('dpp',r'BAO\+desi\+pp '),('dun3',r'BAO\+desi\+un3 '),('ddes5',r'BAO\+desi\+des5 ')): add('P1s.'+k,'k1',r'(?m)^'+t+r'\s*dchi2 \S+\s+'+NUM)
for k,l,z in (('Dov','Dovekie  ','one zero point'),('PP','Pantheon\\+','one zero point')):
    for m,t in (('one','one zero point'),('step','near/far step free'),('code','survey codes free')): add('U.%s.%s'%(k,m),'r2',r'USUAL '+l+r'\s+'+t+r'\s+zp\s+\d+ S '+NUM,2,plus=True); add('Uc.%s.%s'%(k,m),'r2',r'USUAL '+l+r'\s+'+t+r'.*DESI\+CMB '+NUM,1)
# splits of DES, redshift cuts, single surveys
for k,t in (('season','DES by season '),('letter','DES by field letter'),('field','DES by field  '),('both','DES by season and field letter'),('half','DES z<0.5 / z>0.5 split')): add('D.'+k,'r2',r'DESCUT '+q(t)+r'.*with others spa '+NUM)
add('D.z2','r2',r'DES z 0\.20-2\.00 n \d+ spa '+NUM); add('D.z3','r2',r'DES z 0\.30-2\.00 n \d+ spa '+NUM); add('D.nz3','r2',r'DES z 0\.00-0\.30 n '+NUM,0); add('no.season.lo','r2',r'DES season 1 .*without it spa '+NUM); add('no.season.hi','r2',r'DES season 2 .*without it spa '+NUM)
for k,t in (('sdss','SDSS'),('snls','SNLS'),('ps1','PS1 deep')): add('S3.'+k,'r2',r'ONE '+t+r'\s+n\s+\d+ alone spa '+NUM,2,plus=True)
# selection corrections
for k,t in (('0','0.00'),('5','0.50'),('75','0.75'),('15','1.50')): add('C.des'+k,'r6',r'DES correction x '+q(t)+r': DES alone '+NUM); add('C.all'+k,'r6',r'DES correction x '+q(t)+r': DES alone \S+ all codes '+NUM); add('C.tel'+k,'r6',r'DES correction x '+q(t)+r':.*all real telescopes '+NUM)
add('C.both','r7',r'x 0\.0 in DES, x 0\.0 in Pantheon\+: codes '+NUM,2,plus=True); add('C.bothT','r7',r'x 0\.0 in DES, x 0\.0 in Pantheon\+: codes \S+ telescopes '+NUM); add('C.pp','r7',r'x 1\.0 in DES, x 0\.0 in Pantheon\+: codes '+NUM); add('C.fit','r2',r'uncertain by 40 percent \(one common factor\): S spa '+NUM)
add('C.z2','r2',r"\(0\.2, "+NUM,3,absolute=True); add('C.z10','r2',r"\(1\.0, "+NUM,3,absolute=True); add('C.cos.lo','r6',r'effect s=0\.03: codes '+NUM); add('C.cos.hi','r6',r'effect s=0\.20: codes '+NUM); add('sig.z10','r2',r'zero at \.2: \[ 0\.034\s+0\.\s+-0\.039 -0\.057 -0\.063 '+NUM,3,absolute=True)
# double use
add('n.pairs','r2',r'pairs of the same event '+NUM,0); add('n.rho','r2',r'matrix: median '+NUM); add('n.distinct','r2',r'distinct supernovae in the primary set '+NUM,0); add('S3.once','r2',r'each supernova once: spa '+NUM); add('cov.lo','r5',r'factor 0\.5 clip 0\.80 .*?codes spa (-3\.51)',1); add('cov.hi','r5',r'factor 1\.0 clip 0\.97 .*?codes spa (-4\.63)',1)
# mocks of the third program
MT=(('const','constant '),('spread','changing, DESI+CMB spread'),('centre','changing, DESI+CMB best -0.55 -1.27'),('mPP','changing, with Pantheon+ -0.84 -0.62'),('mDov','changing, with Dovekie -0.84 -0.54'),('mDes','changing, with DES -0.75 -0.86'))
for w,s in (('M','20 codes'),('MT','real telescopes')):
    for k,t in MT:
        b=r'MOCK '+s+r'\s+obs \S+ \| '+q(t)+r'\s*median '; add(w+'.'+k+'.med','r3',b+NUM,1,plus=True); add(w+'.'+k+'.lo','r3',b+r'\S+\s+P\(S<=obs\) '+NUM,1,100); add(w+'.'+k+'.hi','r3',b+r'.*P\(S>=2\.3\) '+NUM,1,100)
    b=r'MOCK '+s+r'\s+obs \S+ \| changing, weak -0\.90 -0\.34\s+median '; add(w+'.weak.med','r7',b+NUM,1,plus=True); add(w+'.weak.lo','r7',b+r'\S+ P\(S<=obs\) '+NUM,1,100); add(w+'.weak.hi','r7',b+r'.*P\(S>=2\.3\) '+NUM,1,100); add(w+'.weak.neg','r7',b+r'.*P\(S<0\) '+NUM,0,100)
for k,t in (('usual','nearby +0.04, usual Dovekie list'),('code','nearby +0.04, 20 codes'),('tel','nearby +0.04, real telescopes (Foundation against PS1)')): add('J.'+k,'r3',r'universe, '+q(t)+r'\s+median .*P\(S>=2\.3\) '+NUM,(0 if k=='usual' else 1),100); add('Jm.'+k,'r3',r'universe, '+q(t)+r'\s+median '+NUM,1,plus=True)
add('J1.usual','e1',r'shifted by \+0\.04 mag: usual list median S \S+ P\(S>2\.3\) '+NUM,0,100)
add('tilt','e1',r'tilt -0\.10 mag per ln\(1\+z\) in all telescopes: S '+NUM,2,plus=True)
# points
for k,t in (('centre','w0 -0.552 wa -1.27'),('weak','w0 -0.900 wa -0.34')): add('pt.'+k+'.sn','r3',r'POINT '+q(t)+r'.*codes '+NUM,(1 if k=='centre' else 2),plus=True); add('pt.'+k+'.all','r3',r'POINT '+q(t)+r'.*all three '+NUM,1,plus=True); add('pt.'+k+'.tel','r3',r'POINT '+q(t)+r'.*real telescopes '+NUM,1,plus=True); add('pt.'+k+'.bao','r3',r'POINT '+q(t)+r': DESI\+CMB chi2 '+NUM,1,plus=True)
for k,t in (('pp','w0 -0.838 wa -0.62'),('dov','w0 -0.835 wa -0.54'),('des','w0 -0.752 wa -0.86')): add('pt.'+k+'.sn','r3',r'POINT '+q(t)+r'.*codes '+NUM,1,plus=True)
# contours
for k,t in (('c','with_sn_codes'),('t','with_sn_telescopes')): b='CONTOUR '+t+r'\s+mean w0 '; add('J.w0'+k,'r7',b+NUM); add('J.wa'+k,'r7',b+r'\S+ wa '+NUM); add('J.e0'+k,'r7',b+r'.* sd '+NUM); add('J.ea'+k,'r7',b+r'.* sd \S+ '+NUM)
add('step.dov.c','e1',r'in dov constant '+NUM,0); add('step.dov.ce','e1',r'in dov constant \S+ \+- '+NUM,0); add('step.dov.w','e1',r'in dov constant .*?changing '+NUM,0); add('step.dov.we','e1',r'in dov constant .*?changing \S+ \+- '+NUM,0); add('step.pp.c','e1',r'in pp constant '+NUM,0); add('step.pp.ce','e1',r'in pp constant \S+ \+- '+NUM,0)
add('tie5','e1',r'S of dov .*? 5 mmag: '+NUM); add('tie20','e1',r'S of dov .*? 20 mmag: '+NUM); add('kam.dovcode','r5',r'Dovekie list, complete matrix, by code spa \S+ desi '+NUM)
add('S3d.step','r7',r'one free step near/far: S spa \S+ desi '+NUM)
add('om.sn','u1',r'matter = '+NUM,3); add('om.sne','u1',r'matter = \S+ \+- '+NUM,3); add('om.pri','k1',r'(?m)^BAO\+spa\s+dchi2 .*? Om '+NUM,3)
# power, from covariances only
add('pw.c.lo','p1',r'all telescopes .*truth constant: \S+ \S+ \S+ \S+ \S+ P\(S<-2\.3\)='+NUM,0,100); add('pw.c.med','p1',r'all telescopes .*truth constant: \S+ \S+ '+NUM,1); add('pw.c.min','p1',r'all telescopes .*truth constant: '+NUM,1); add('pw.c.hi','p1',r'all telescopes .*truth constant: .*?P\(S>2\.3\)='+NUM,1,100); add('pw.w.hi','p1',r'all telescopes .*truth changing: .*?P\(S>2\.3\)='+NUM,0,100); add('pw.w.lo','p1',r'all telescopes .*truth changing: .*?P\(S<-2\.3\)='+NUM,0,100)
def value(z):
    key,log,pat,dec,scale,ab,plus=z; m=re.search(pat,T[log])
    if not m: raise SystemExit('no match for %s in %s: %s'%(key,log,pat))
    v=float(m.group(1))*scale; v=abs(v) if ab else v; s='%.*f'%(dec,v+(1e-9 if v>0 else -1e-9)); s='0' if s in('-0','0') else s
    if float(s)==0 and s[0]=='-': s=s[1:]
    return ('+' if plus and v>0 else '')+s,m.group(0)[-90:].replace('\n',' ')
def values():
    o={}; [o.__setitem__(z[0],value(z)) for z in Z]; assert len(o)==len(Z),'double key'
    o['kamsum']=('%.2f'%(float(o['lnB0d'][0])+float(o['S3d.step'][0])),'sum of lnB0d and S3d.step'); return o
if __name__=='__main__':
    o=values()
    with open(os.path.join(ROOT,'tex','numbers.tex'),'w') as f: f.write('% written by scripts/paper_numbers.py\n'+''.join('\\expandafter\\def\\csname v@%s\\endcsname{%s}\n'%(k,v[0]) for k,v in o.items()))
    with open(os.path.join(ROOT,'tables','paper_numbers.csv'),'w',newline='') as f: w=csv.writer(f,lineterminator='\n'); w.writerow(['key','value','log_file','text_in_log']); src={z[0]:'analysis/'+L[z[1]] for z in Z}; [w.writerow([k,v[0],src.get(k,'derived'),v[1]]) for k,v in o.items()]
    print('numbers written',len(o))
