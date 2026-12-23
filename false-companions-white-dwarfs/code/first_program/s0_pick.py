"""Sample ranks (GF21) -> DR4 numbers (position and proper motion match with the DR4 list), plus quiet control stars."""
import pandas as pd,numpy as np,sys; sys.path.insert(0,'./first_program'); import wdfit as W; D=W.D
g=pd.read_pickle(D+'gf21.pkl'); g=g[(g.Pwd>.75)&(g.Plx>16.667)&g.Gmag.notna()].copy()
s=np.exp(np.interp(g.Gmag,[12,13,14.5,17,19,20.5],np.log([.05,.05,.1,.27,.78,2.2]))); g['sn5']=(9*.62)**(1/3)*5/1047.57/.62*g.Plx/s*np.sqrt(38)
g=g.sort_values('sn5',ascending=False).reset_index(drop=True); g['rank']=g.index+1
d=pd.read_csv(D+'wd60.csv') if len(open(D+'wd60.csv').read(400))>50 and not open(D+'wd60.csv').read(3)=='ERR' else None
g['dr4']=g.GaiaEDR3
if d is not None:
    have=set(d.source_id); n=0; x=np.radians(d.ra.values),np.radians(d.dec.values)
    for i,r in g[~g.GaiaEDR3.isin(have)].iterrows():
        a,b=np.radians(r.RA_ICRS),np.radians(r.DE_ICRS); sep=np.degrees(np.hypot((x[0]-a)*np.cos(b),x[1]-b))*3600; ok=(sep<12)&(abs(d.phot_g_mean_mag.values-r.Gmag)<.4)
        if ok.sum()==1: g.loc[i,'dr4']=d.source_id.values[ok][0]; n+=1
    print('DR4 list',len(d),'GF21 numbers found in it',g.GaiaEDR3.isin(have).sum(),'of',len(g),'renamed',n, 'first 800: missing',(~g.dr4.isin(have))[:800].sum())
g.to_csv(D+'sample.csv',index=False); open(D+'ids_A.txt','w').write('\n'.join(map(str,g.dr4[:400]))); open(D+'ids_B.txt','w').write('\n'.join(map(str,g.dr4[400:800])))
print('sample A: G',g.Gmag[:400].describe()[['min','50%','max']].tolist(),'dist pc',(1000/g.Plx[:400]).describe()[['min','50%','max']].tolist(),'WD0141 rank',g[g.GaiaEDR3==4698424845771339520]['rank'].tolist(),'EGGR199',g[g.GaiaEDR3==1711005951573009792]['rank'].tolist())
