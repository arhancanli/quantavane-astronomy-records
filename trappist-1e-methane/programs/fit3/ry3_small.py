import os,sys,json; C2=os.path.dirname(os.path.abspath(__file__))+'/'; sys.dont_write_bytecode=True; sys.path[:0]=[C2,C2+'../code/']; os.chdir(C2+'..')
import numpy as np, ry3_run as R, ry3_fit as F
o=json.load(open(C2+'third.json'))
for n in ('CH4|0.06|1.5','CH4|0.06|0.01','CH4|0.001|1','CO2|0.01|1','CO2|0.0004|1'):
    for k in (('e new',) if 'CH4' in n else ('e all - mean b','pairs')): print(n,k,'excluded by variant',{v:round(o[n+'|'+v]['res'][k][4],2) for v in('main','v1','v2','v3','v4','v5','v6','v7')},'A/s main %.2f'%o[n+'|main']['res'][k][3])
    r=o[n+'|main']['res']; print('   tau e new %.2f, tau b %.2f, tau pairs %.2f'%(r['e new'][2],r['b in e units'][2],r['pairs'][2]))
# program 1: planet b alone with its own weights, scatter between visits
SP=json.load(open(C2+'compare.json')); l=np.log(R.WL)
for V in (68,): 
    K=np.exp(-(l[:,None]-l[None])**2/2/.18**2)*V**2+1e6
    for t in ('P1','P1short','P3','P2'):
        a=[];s=[]
        for v in F.VIS:
            if f'{v}|1' in SP['spec'][t]: Ci=np.linalg.inv(K+np.diag(np.array(SP['err'][t][f'{v}|1'])**2)*.679**2); T=R.TT[R.CH]; q=T@Ci@T; a.append(.679*T@Ci@np.array(SP['spec'][t][f'{v}|1'])/q); s.append(q**-.5)
        a=np.array(a);s=np.array(s); w=1/s**2; m=R.re_mean(a,np.diag(s**2)); print('planet b, CH4, weights of program 1,',t,'formal %+.2f+-%.2f (%.1f), chi2 %.0f/%d, with scatter %+.2f+-%.2f (%.1f sigma)'%((a*w).sum()/w.sum(),w.sum()**-.5,(a*w).sum()/w.sum()**.5,((a-(a*w).sum()/w.sum())**2*w).sum(),len(a)-1,m[0],m[1],m[3]))
# the lane's own measure of agreement (rocky_diag), with and without the flare visit
import rocky_diag
