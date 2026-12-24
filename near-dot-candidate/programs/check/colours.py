# colours, slopes, light curve in the infrared, luminosity: all from ../../tables and ../../data. Needs only plain Python 3.
import csv,math,os,statistics as st
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','')
P={}
for r in csv.DictReader(open(D+'tables/photometry.csv')): P[(r['object'],r['catalogue'],r['quantity'])]=float(r['value'])
E={r['object']:float(r['E_BV']) for r in csv.DictReader(open(D+'tables/dust.csv'))}; Z=dict(A=.2149,B=.191,J1022=.2228,J1717=.1956,J1025=.1007)
PS,SD,DE,WI,VH,UK,TM,GA='II/349/ps1','V/154/sdss16','II/371/des_dr2','II/328/allwise','II/367/vhs_dr5','II/319/las9','II/246/out','II/335/galex_ais'
LAW=[(.153,2.64),(.227,2.90),(.354,1.57),(.48,1.20),(.62,.86),(.64,.82),(.75,.64),(.78,.60),(.866,.49),(.92,.44),(.96,.41),(.99,.39),(1.25,.28),(1.63,.18),(2.15,.115),(3.37,.05),(30.,.0)]   # A/A_V, usual Milky Way law, R=3.1
def k(l):                                                 # A(lambda)/E(B-V)
    for (a,x),(b,y) in zip(LAW,LAW[1:]):
        if a<=l<=b: t=math.log(l/a)/math.log(b/a); return 3.1*(x+t*(y-x))
    return 0.
def points(n):
    L=[(.153,GA,'FUVmag',0),(.227,GA,'NUVmag',0),(.354,SD,'upmag',0)]
    L+=[(.48,DE,'gmagPSF',0),(.64,DE,'rmagPSF',0),(.78,DE,'imagPSF',0),(.92,DE,'zmagPSF',0),(.99,DE,'YmagPSF',0)] if n=='B' else [(.481,PS,'gmag',0),(.617,PS,'rmag',0),(.752,PS,'imag',0),(.866,PS,'zmag',0),(.962,PS,'ymag',0)]
    L+={'B':[(1.25,VH,'Jap3',.92),(1.63,VH,'Hap3',1.38),(2.15,VH,'Ksap3',1.86)],'J1717':[(1.25,TM,'Jmag',.92),(1.63,TM,'Hmag',1.38),(2.15,TM,'Kmag',1.86)]}.get(n,[(1.25,UK,'Jmag1',.92),(1.63,UK,'Hmag',1.38),(2.15,UK,'Kmag',1.86)])
    L+=[(3.37,WI,'W1mag',2.699),(4.62,WI,'W2mag',3.339),(12.08,WI,'W3mag',5.174),(22.2,WI,'W4mag',6.62)]
    return [(l,P[(n,c,q)]+o) for l,c,q,o in L if (n,c,q) in P]
def sed(n): return [(l/(1+Z[n]),3e14/l*10**(-.4*(m-k(l)*E[n]))) for l,m in points(n)]
def uvslope(n):
    e=E[n]; u,g=P[(n,SD,'upmag')],P[(n,SD,'gpmag')]; x=(u-k(.354)*e)-(g-k(.477)*e); s=lambda y: (math.log(10**(-.4*y)*(477/354)**2))/math.log(354/477); return s(x),math.hypot(P[(n,SD,'e_upmag')],P[(n,SD,'e_gpmag')])*.921/math.log(477/354),x
def visits(m,e):
    R=[r for r in csv.DictReader(open(D+'data/neowise_A.csv')) if r[m] and r[e] and float(r['qual_frame'])>0 and float(r['qi_fact'])>0 and float(r['saa_sep'])>5 and r['moon_masked'][:2]=='00']; R=sorted((float(r['mjd']),float(r[m]),float(r[e])) for r in R); V=[[R[0]]]; X=[]
    for p in R[1:]:
        if p[0]-V[-1][-1][0]>30: V.append([])
        V[-1].append(p)
    for v in V:
        md=st.median(p[1] for p in v); sc=max(.02,1.48*st.median(abs(p[1]-md) for p in v)); x=[p for p in v if abs(p[1]-md)<4*sc]
        if len(x)>=3: X.append((st.mean(p[0] for p in x),st.mean(p[1] for p in x),max(st.stdev(p[1] for p in x),st.mean(p[2] for p in x))/math.sqrt(len(x))))
    w=[1/x[2]**2 for x in X]; mu=sum(a*x[1] for a,x in zip(w,X))/sum(w); return X,mu,sum(a*(x[1]-mu)**2 for a,x in zip(w,X))
if __name__=='__main__':
    for n in Z: print(n,'E(B-V) %.3f'%E[n],'g-z %.2f'%((P.get((n,PS,'gmag')) or P[(n,DE,'gmagPSF')])-(P.get((n,PS,'zmag')) or P[(n,DE,'zmagPSF')])-(k(.48)-k(.87))*E[n]),'W1-W2 %.2f W2-W3 %.2f W3-W4 %.2f'%tuple(P[(n,WI,'W%dmag'%i)]-P[(n,WI,'W%dmag'%(i+1))] for i in(1,2,3)),'psf-kron r %s'%('%.2f'%(P[(n,PS,'rmag')]-P[(n,PS,'rKmag')]) if (n,PS,'rmag') in P else '-'))
    for n in('A','J1022','J1717','J1025'): print(n,'slope of f_lambda between u and g (rest %.0f-%.0f nm): %.1f +- %.1f, u-g %.2f'%(354/(1+Z[n]),477/(1+Z[n]),*uvslope(n)))
    print('B z-Y %.2f'%(P[('B',DE,'zmagPSF')]-P[('B',DE,'YmagPSF')]),'J-K B %.2f J1022 %.2f'%(P[('B',VH,'Jap3')]-P[('B',VH,'Ksap3')],P[('J1022',UK,'Jmag1')]-P[('J1022',UK,'Kmag')]))
    a,b=dict(points('B')),dict(points('J1022')); g=lambda d,l: min(d,key=lambda x:abs(math.log(x/l))); c=[(l,a[g(a,l)]-k(l)*E['B']-b[g(b,l)]+k(l)*E['J1022']) for l in(.48,.63,.77,.9,.98,1.25,1.63,2.15,3.37,4.62,12.08,22.2)]; print('B minus J1022, dust removed:',[(l,round(x,2)) for l,x in c]); q=[x for l,x in c if l<20]; print('  scatter without the 22 micron band %.2f mag, neighbour steps up to %.2f (all) '%(st.pstdev(q),max(abs(c[i+1][1]-c[i][1]) for i in range(len(c)-1))),'mean %.2f'%st.mean(q))
    for m,e in(('w1mpro','w1sigmpro'),('w2mpro','w2sigmpro')): X,mu,c2=visits(m,e); print(m[:2].upper(),'visits',len(X),'mean %.2f chi2 %.0f for %d, %.1f years'%(mu,c2,len(X)-1,(X[-1][0]-X[0][0])/365.25))
    d=1.0607e3*3.0857e24; z=P[('A',PS,'zmag')]-k(.866)*E['A']; fl=3.631e-20*10**(-.4*z)*3e18/8660**2; F=586*1.2149*fl; print('A: H-alpha flux %.1e erg/s/cm2, luminosity %.1e erg/s (Gaia width times z-band light)'%(F,4*math.pi*d*d*F))
