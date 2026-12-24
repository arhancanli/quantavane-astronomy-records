"""Second pull for RULE2: every star with the GD-1 colour (CMD_cut of TPW25) in -38.5<phi1<-25, from 4.2 deg below to 4.2 deg above the stream, NO cut on motion. And the DR4 motions of the 938 members of Palau+2026 for the orbit."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from tapr_darklump import q; from dl_common import H
D=np.genfromtxt(H+'/data/tpw_strip.txt'); ID=[l.split()[0] for l in open(H+'/data/tpw_strip.txt')]; c=np.load(H+'/data/track_dr3.npz')['c']; d=D[:,2]-np.polyval(c,D[:,1])
s=(D[:,1]>-38.5)&(D[:,1]<-25)&(np.abs(d)<4.2)&(np.abs(d)>.3); A=[ID[i] for i in np.where(s)[0]]; B=[l.split(',')[0] for l in open(H+'/data/dr4_err_palau.csv')][1:]
cols='source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,ruwe'
def run(ids,f):
    done={l.split(',')[0] for l in open(f)} if os.path.exists(f) else set(); new=not done; ids=[i for i in dict.fromkeys(ids) if i not in done]; o=open(f,'a'); print(f[-14:],'to ask',len(ids),flush=True)
    for i in range(0,len(ids),400):
        t=q(f"select n.dr3_source_id,n.angular_distance,{','.join('s.'+x for x in cols.split(','))} from gaiadr4.dr3_neighbourhood n join gaiadr4.gaia_source s on s.source_id=n.source_id where n.dr3_source_id in ({','.join(ids[i:i+400])})",9000)
        if t.startswith('ERR'): print(t[:200]); return
        L=t.strip().split('\n'); o.write(('' if not new or i else L[0]+'\n')+'\n'.join(L[1:])+'\n'); o.flush()
    o.close(); n=len({l.split(',')[0] for l in open(f)})-1; print('RESULT',f[-14:],'answered',n,'of',len(ids)+len(done),flush=True)
run(B,H+'/data/dr4_palau.csv'); run(A,H+'/data/dr4_box2.csv')
