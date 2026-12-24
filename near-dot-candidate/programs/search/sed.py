import json,csv,math
A=dict(g=3.214,r=2.165,i=1.592,z=1.211,w1=.184,w2=.113,w3=.0241,w4=.00910); LAM=dict(g=.480,r=.641,i=.780,z=.920,w1=3.37,w2=4.62,w3=12.1,w4=22.2)
f=lambda x: float(x) if x not in('','NaN','nan',None) else float('nan')
def best(rows):
    B={}
    for x in rows:
        if x['id'] not in B or f(x['sep'])<f(B[x['id']]['sep']): B[x['id']]=x
    return B
def sed(D):
    L=best(D.get('ls',[])); L9=best(D.get('ls9',[])); W=best(D.get('aw',[])); O={}
    for i in set(L)|set(L9)|set(W):
        x=L.get(i) or L9.get(i); r={}
        if x:
            e=f(x['ebv']); r['ebv']=e; r['type']=x['type']; r['shape_r']=f(x['shape_r'])
            for b in A:
                v=x.get('flux_'+b); r[b]=f(v)*10**(.4*A[b]*e) if v not in(None,'') else float('nan')
            lg=lambda a,b: math.log10(a/b) if a>0 and b>0 else float('nan')
            r['w1z']=lg(r['w1'],r['z']); r['gr']=2.5*lg(r['r'],r['g']); r['rz']=2.5*lg(r['z'],r['r']); r['w3w1']=lg(r['w3'],r['w1']); r['w4w1']=lg(r['w4'],r['w1']); r['w12']=2.5*lg(r['w2'],r['w1'])+2.699-3.339+0
        w=W.get(i)
        if w:
            r['W1'],r['W2'],r['W3'],r['W4']=[f(w[k]) for k in('w1mpro','w2mpro','w3mpro','w4mpro')]; r['s3']=f(w['w3snr']); r['s4']=f(w['w4snr']); r['J'],r['K']=f(w['j_m_2mass']),f(w['k_m_2mass'])
        O[i]=r
    return O
if __name__=='__main__':
    import sys,statistics as st
    D=json.load(open('phot_ctl2.json')); O=sed(D); C={r['id'].replace("'",''):r for r in csv.DictReader(open('pos_ctl.csv'))}
    for c in('dot','dot2'):
        for i,r in O.items():
            if C.get(i,{}).get('cls')==c: print(c,i[:20],'z='+C[i]['z'][:5],r.get('type'),*['%s=%.2f'%(k,r[k]) for k in('ebv','gr','rz','w1z','w12','w3w1','w4w1') if k in r],'W23=%.2f s3=%.1f J-K=%.2f'%(r.get('W2',9)-r.get('W3',0),r.get('s3',0),r.get('J',float('nan'))-r.get('K',float('nan'))))
    q=[r for i,r in O.items() if C.get(i,{}).get('cls')=='redagn']; import numpy as np
    for k in('gr','rz','w1z','w12','w3w1','w4w1'): print('redagn',k,len(q),np.nanpercentile([r.get(k,np.nan) for r in q],[2,5,10,25,50,75,95]).round(2))
