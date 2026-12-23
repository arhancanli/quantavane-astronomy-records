"""Downloads the Gaia stars used here from the public archive (needs the network, some hours).  python code/gaia_fetch.py [FOLDER] [clusters|dr3|clouds|quasars]
One query at a time. The server stops queries after about 60 s, so a field that fails is cut into 7 smaller circles that cover it; every answer is checked against count(*). Files that exist are kept. The default folder is data/gaia."""
from tips_lib import *
import sys,time,urllib.request,urllib.parse,urllib.error
OUT=os.path.join(sys.argv[1] if len(sys.argv)>1 else DATA+'gaia',''); WHAT=sys.argv[2:] or ['clusters','dr3','clouds','quasars']
def tap(sql,to=110):
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=2000000)).encode()
    try: return urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/tap-server/tap/sync',d,{'User-Agent':'research-client'}),timeout=to).read().decode()
    except urllib.error.HTTPError as e: return 'ERR %d '%e.code+' '.join(e.read().decode('utf8','ignore').split())[-200:]
    except Exception as e: return 'ERR '+repr(e)[:100]
def checked(cols,body):
    """rows of one query, or None if the count does not agree"""
    r=tap('select '+cols+body)
    if r.startswith('ERR'): return None
    n=tap('select count(*) as nn'+body); L=r.strip().split('\n'); return L if not n.startswith('ERR') and int(n.split()[1])==len(L)-1 else None
def circle(cols,table,ra,dec,R,cut,depth=0):
    body=f' from {table} where 1=contains(point(ra,dec),circle({ra:.6f},{dec:.6f},{R:.5f})) and {cut}'
    for k in range(1 if depth<2 and R>.2 else 5):
        L=checked(cols,body)
        if L: return L[0],L[1:]
        time.sleep(8)
    if depth>=2: raise RuntimeError('field failed')
    A=[]
    for i in range(7): a=math.radians(60*i); d=0 if i==6 else .8660254*R; h,l=circle(cols,table,ra+d*math.cos(a)/math.cos(math.radians(dec)),dec+d*math.sin(a),R/2*1.004,cut,depth+1); A+=l
    return h,A
def save(name,h,A):
    u={l.split(',')[0]:l for l in A}; open(OUT+name,'w').write(h+'\n'+'\n'.join(u.values())+'\n'); print(name,len(u),'stars',flush=True)
BASE='source_id,ra,dec,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,phot_g_mean_mag,bp_rp,nu_eff_used_in_astrometry,ecl_lat,visibility_periods_used,ipd_frac_multi_peak,'; DR4=BASE+'tentative_parallax_bias,astrometric_gof_al,unreliable_astrometry,astrometry_origin,ruwe'; DR3=BASE+'astrometric_params_solved,pseudocolour,ruwe'
def members(rel,cols):
    for n in(ALL if rel=='dr4' else parallaxes('dr3')):
        f=f'mem_{rel}_{n}.csv'; c=C[n]
        if os.path.exists(OUT+f): continue
        R=.7 if n in('104','5139') else .5; s0=16 if n=='5139' else 12 if n=='104' else 8; w=float('%.3f'%(2.5*math.sqrt((s0/4.74/float(c['d_bv']))**2+.18**2))); a,d=float(c['pmra']),float(c['pmdec'])
        save(f,*circle(cols,f'gaia{rel}.gaia_source',float(c['ra']),float(c['dec']),R,f'phot_g_mean_mag between 13 and 18 and pmra>{a-w:.4f} and pmra<{a+w:.4f} and pmdec>{d-w:.4f} and pmdec<{d+w:.4f}'))
def clouds():
    """giants of the Magellanic Clouds: 8 fields on a ring in each"""
    for g,(a0,d0,rr,R,x,y,hx,hy) in dict(lmc=(80.9,-69.75,3.5,.7,1.9,.3,.8,1.0),smc=(13.2,-72.83,1.4,.5,.8,-1.22,.6,.5)).items():
        for k in range(8):
            t=math.radians(45*k); d=d0+rr*math.sin(t); a=a0+rr*math.cos(t)/math.cos(math.radians(d))
            if not os.path.exists(OUT+f'{g}_{k}.csv'): save(f'{g}_{k}.csv',*circle(DR4,'gaiadr4.gaia_source',a,d,R,f'phot_g_mean_mag between 13 and 17.2 and pmra between {x-hx:.3f} and {x+hx:.3f} and pmdec between {y-hy:.3f} and {y+hy:.3f}'))
def pixel(nside,ra,dec):
    """HEALPix number (nested), which is also the first part of the Gaia star number"""
    z=np.sin(np.radians(dec));p=np.radians(ra%360);tt=(p*2/np.pi)%4;za=abs(z); j=nside*(.5+tt);k=nside*z*.75; jp=np.floor(j-k).astype(int);jm=np.floor(j+k).astype(int);fp=jp//nside;fm=jm//nside
    fe=np.where(fp==fm,(fp%4)+4,np.where(fp<fm,fp%4,(fm%4)+8)); xe=jm&(nside-1);ye=nside-(jp&(nside-1))-1; nt=np.minimum(tt.astype(int),3);tp=tt-nt;t=nside*np.sqrt(3*(1-za));a=np.minimum((tp*t).astype(int),nside-1);b=np.minimum(((1-tp)*t).astype(int),nside-1)
    f=np.where(za<=2/3,fe,np.where(z>=0,nt,nt+8));x=np.where(za<=2/3,xe,np.where(z>=0,nside-b-1,a));y=np.where(za<=2/3,ye,np.where(z>=0,nside-a-1,b));s=np.zeros_like(x)
    for i in range(12): s|=((x>>i)&1)<<(2*i)|((y>>i)&1)<<(2*i+1)
    return f*nside*nside+s
def quasars():
    """Gaia-CRF4 quasars within about 4 degrees of the 36 clusters of the rule"""
    g=np.random.default_rng(1); S=1<<49; q='s.'+',s.'.join('source_id,ra,dec,parallax,parallax_error,tentative_parallax_bias,phot_g_mean_mag,nu_eff_used_in_astrometry,astrometric_gof_al,astrometry_origin'.split(','))
    for n,c in C.items():
        r=4*np.sqrt(g.random(20000));t=2*np.pi*g.random(20000);d=float(c['dec'])+r*np.sin(t);a=float(c['ra'])+r*np.cos(t)/np.cos(np.radians(d)); p=np.unique(pixel(32,a,d)); A=[]
        if os.path.exists(OUT+f'qso_{n}.csv'): continue
        for z in np.split(p,np.where(np.diff(p)>1)[0]+1):
            for k in range(5):
                L=checked(q,f" from gaiadr4.gaia_crf4 as k join gaiadr4.gaia_source as s on s.source_id=k.source_id where k.source_id>={int(z[0])*S} and k.source_id<{(int(z[-1])+1)*S} and k.in_crf4='true' and s.phot_g_mean_mag<20")
                if L: break
                time.sleep(8)
            else: raise RuntimeError('quasars failed')
            h=L[0]; A+=L[1:]
        save(f'qso_{n}.csv',h,A)
if __name__=='__main__':
    os.makedirs(OUT,exist_ok=True)
    if 'clusters' in WHAT: members('dr4',DR4)
    if 'dr3' in WHAT: members('dr3',DR3)
    if 'clouds' in WHAT: clouds()
    if 'quasars' in WHAT: quasars()
