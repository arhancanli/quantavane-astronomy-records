"""New main table, law H_r 5 to 23, all columns. argv: the folder of this release"""
import sys,json,numpy as np; B=sys.argv[1]; sys.path.insert(0,B+'/separate_check/code'); import c4_laws as L
d=json.load(open(B+'/third_program/data/final.json'))['main']; H,M=np.array(d['H']),np.array(d['R'])
for q in L.QQ:
    x,a,b=[L.expect(H,M,q,lo=l,hi=23.25) for l in (5.,17.,19.)]; print('q %.1f all %.1f (%.1f-%.1f) none %.4f | >2 km active %.1f %.3f | >0.8 km active %.1f %.3f | two %.4f | density limit %.3f | Rubin %.1f printed %.1f | share above 2 km %.2f'%(q,x,x/1.65,x*1.65,L.none(x),a,L.none(a),b,L.none(b),L.none(x,k=2),L.limit(x),L.limit(x)*L.DOR[q],.1*L.DOR[q],1-a/x))
print('slope limit with all above 2 km active %.2f'%L.slope(H,M,lo=17.,hi=23.25),'| smallest chance with all above 0.8 km active',round(min(L.none(L.expect(H,M,q,lo=19.,hi=23.25)) for q in np.arange(2.3,4.5,.05)),3)); print('RESULT table done')
