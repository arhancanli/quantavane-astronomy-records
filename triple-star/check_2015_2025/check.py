"""Strength of the extra eclipses in the ASAS-SN visits, from the table alone. usage: python check.py (plain Python, one second)
model: change = level of each camera + B x ordinary eclipses + A x third star, weights 1/error^2, flagged frame left out; level, A and B fitted together"""
import csv,os
R=[r for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'data','asassn_visits.csv'))) if r['flagged_bad']=='0']; g=lambda r,k:float(r[k]); C=sorted({r['camera_band'] for r in R}); n=len(C)+2
def solve(M,v):
    k=len(v); M=[a[:]+[b]+[1. if i==j else 0. for j in range(k)] for i,(a,b) in enumerate(zip(M,v))]
    for i in range(k):
        p=max(range(i,k),key=lambda q:abs(M[q][i])); M[i],M[p]=M[p],M[i]; d=M[i][i]; M[i]=[x/d for x in M[i]]
        for q in range(k):
            if q!=i: f=M[q][i]; M[q]=[x-f*y for x,y in zip(M[q],M[i])]
    return [m[k] for m in M],[m[k+1+i] for i,m in enumerate(M)]
N=[[0.]*n for _ in range(n)]; v=[0.]*n
for r in R:
    x=[0.]*n; x[C.index(r['camera_band'])]=1.; x[-2]=g(r,'ordinary_eclipse_model_percent'); x[-1]=g(r,'third_star_model_percent'); w=1/g(r,'error_percent')**2; y=g(r,'change_percent'); I=[i for i in range(n) if x[i]]
    for i in I:
        v[i]+=w*x[i]*y
        for j in I: N[i][j]+=w*x[i]*x[j]
s,c=solve(N,v); print('visits %d; ordinary eclipses %.2f +- %.2f of the model; third star %.2f +- %.2f of the prediction, %.1f standard errors'%(len(R),s[-2],c[-2]**.5,s[-1],c[-1]**.5,s[-1]/c[-1]**.5))
