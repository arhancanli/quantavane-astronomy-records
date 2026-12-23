import sys,json; W=sys.argv[2]; sys.argv=sys.argv[:2]; sys.path.insert(0,sys.argv[1]); from ck2_lib import *; from ck2_orb import kep
O=np.load(D+'mc_5631957531114701056.npy'); R=np.radians
def curve(t,P,e,a,inc,w,m0,plx): E=kep(2*np.pi*t/P-m0,e); nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); K=29.7847*a/plx*np.sin(R(inc))/(P/365.25)/np.sqrt(1-e*e); return K*(np.cos(nu+R(w))+e*np.cos(R(w))),K
jd=np.array([2461451.5+14*k for k in range(-1,6)]+[2461526.5]); t=jd-2457936.875; A=[];B=[];K=[]
for o in O:
    a,k1=curve(t,o[0],o[1],o[2],o[3],o[5],o[13],o[12]); b,k2=curve(t,o[6],o[7],o[8],o[9],o[11],o[14],o[12]); A.append(-a+b); B.append(-a-b); K.append((k1,k2))
A,B,K=map(np.array,(A,B,K)); F={}
for n,V in(('172',A),('116',B)): c=V[:,-1]-V[:,1]; F[n]=dict(v=list(np.median(V,0)),sd=list(V.std(0)),change=float(np.median(c)),change_sd=float(c.std())); print(n,np.median(V,0).round(2),'+-',V.std(0).round(2),'change %.2f +- %.2f'%(np.median(c),c.std()))
F['K']=[float(np.median(K[:,0])),float(np.median(K[:,1])),float(K[:,1].std())]; print(F['K'],jd); json.dump(F,open(W+'/kepler_rv.json','w'),indent=1)
