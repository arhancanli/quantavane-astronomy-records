"""My model against printed PLATON numbers for planet c (Rathcke and Buchhave 2026, Table 9): 'equivalent amplitude' = least-squares height of the pure-gas 1 bar template."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, rocky_tmpl as TT, rocky_model as M
X=TT.tables(340); ed=np.arange(1.65,5.151,.05); w=(ed[1:]+ed[:-1])/2; wt=1/np.interp(w,[1.65,2.2,3,4,5.1],[70,60,80,110,190.])**2
sp=lambda mix,p: M.bins(*M.depth(X,mix,p,T=340,pl='c'),ed)
def eq(m,t): t=t/np.ptp(t); t=t-np.average(t,weights=wt); return (wt*t*(m-np.average(m,weights=wt))).sum()/(wt*t*t).sum()
P={'CO2 pure':({'CO2':1.},'CO2',103,145),'N2+1% CO2':({'CO2':.01},'CO2',87,154),'N2+1% CH4':({'CH4':.01},'CH4',179,232),'N2+1% H2O':({'H2O':.01},'H2O',74,137)}
for n,(m,g,a,b) in P.items():
    t=sp({g:1.},1.); print(n,'mine 0.1 / 1 bar %.0f %.0f'%(eq(sp(m,.1),t),eq(sp(m,1.),t)),'printed',a,b)
print('RESULT check2')
