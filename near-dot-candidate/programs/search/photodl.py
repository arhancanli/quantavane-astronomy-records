"""photometry and spectra lists from the Astro Data Lab. usage: photodl.py POS.csv OUT.json [tables,comma]"""
import sys,csv,json,time; sys.path.insert(0,'.')
from dl import dl
T=dict(ls=('ls_dr10.tractor','ra','dec',.0005,'type,ebv,flux_g,flux_r,flux_i,flux_z,flux_w1,flux_w2,flux_w3,flux_w4,flux_ivar_w3,flux_ivar_w4,shape_r,dchisq_1,dchisq_2'),
 ls9=('ls_dr9.tractor','ra','dec',.0005,'type,ebv,flux_g,flux_r,flux_z,flux_w1,flux_w2,flux_w3,flux_w4,shape_r'),
 aw=('allwise.source','ra','dec',.0007,'w1mpro,w2mpro,w3mpro,w4mpro,w1snr,w2snr,w3snr,w4snr,cc_flags,ext_flg,var_flg,j_m_2mass,h_m_2mass,k_m_2mass'),
 sm=('skymapper_dr4.master','raj2000','dej2000',.0006,'*'),
 ns=('nsc_dr2.object','ra','dec',.0005,'ebv,umag,gmag,rmag,imag,zmag,ymag,class_star,fwhm'),
 desi=('desi_dr1.zpix','mean_fiber_ra','mean_fiber_dec',.0006,'targetid,survey,program,healpix,z,zwarn,spectype,subtype'),
 sdss=('sdss_dr17.specobj','ra','dec',.0008,'plate,mjd,fiberid,z,class,subclass'))
def go(P,out,which=None):
    try: D=json.load(open(out))
    except Exception: D={}
    for k,(t,a,d,rad,c) in T.items():
        if k in D or (which and k not in which): continue
        rows=[]; ok=True
        for i in range(0,len(P),40):
            b=P[i:i+40]+[('ctl',156.37622,14.035387)]; v=','.join("('%s',%.6f,%.6f)"%x for x in b); cols='t.*' if c=='*' else ','.join('t.'+x for x in c.split(','))
            for n in range(3):
                try:
                    r=dl(f"select p.id,p.pra,p.pdec,q3c_dist(p.pra,p.pdec,t.{a},t.{d})*3600 as sep,{cols} from {t} as t,(values {v}) as p(id,pra,pdec) where q3c_join(p.pra,p.pdec,t.{a},t.{d},{rad})"); break
                except Exception as e: r=None; m=(repr(e)+str(getattr(e,'read',lambda:b'')()[:200]))[:260]; time.sleep(3)
            if not isinstance(r,list): print(k,'ERR',m if r is None else str(r)[:200],flush=True); ok=False; break
            rows+=r
        if ok: D[k]=rows; json.dump(D,open(out,'w')); print(k,'rows',len(rows),'objects',len({x['id'] for x in rows}),'control',sum(x['id']=='ctl' for x in rows),flush=True)
if __name__=='__main__':
    P=[(r['id'].replace("'",''),float(r['ra']),float(r['dec'])) for r in csv.DictReader(open(sys.argv[1]))]; go(P,sys.argv[2],sys.argv[3].split(',') if len(sys.argv)>3 else None); print('RESULT',len(P))
