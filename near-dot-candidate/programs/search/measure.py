"""neardots: numbers read off one Gaia BP/RP mean spectrum. All fluxes on the 'value_added' calibration, 2 nm grid."""
import sys,json,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/cal'); import numpy as np
from spec import design
WB=np.arange(400,650,2.); WR=np.arange(640,962,2.); DB=design('bp',WB); DR=design('rp',WR)
def mean(w,f,a,b):
    m=(w>=a)&(w<=b); return float(np.mean(f[m])) if m.sum()>2 else float('nan')
def measure(d):
    f=np.dot(d['rp'],DR); m=(WR>=680)&(WR<=925); best=None
    # matched box: mean of +-6 nm minus mean of the two sides at 26..60 nm (one side if the other is off the grid)
    for w0 in WR[m]:
        top=mean(WR,f,w0-6,w0+6); L=mean(WR,f,w0-62,w0-26); R=mean(WR,f,w0+26,w0+62); c=np.nanmean([L,R]); s=top-c
        if best is None or s>best[0]: best=(s,w0,L,R)
    s,w0,L,R=best; pk=WR[np.argmax(np.where(abs(WR-w0)<=10,f,-9e9))]
    L=mean(WR,f,pk-70,pk-26); R=mean(WR,f,pk+26,pk+70); c=np.nanmean([L,R]); x=np.linspace(-24,24,25); base=L+(R-L)*(WR-(pk-48))/96 if np.isfinite(L+R) else np.full(len(WR),c)
    k=abs(WR-pk)<=24; ew=float(np.sum((f-base)[k])*2/c) if c>0 else float('nan')
    side=(abs(WR-pk)>26)&(abs(WR-pk)<=110)&(WR>655)&(WR<945); P=np.polyfit(WR[side],f[side],2 if side.sum()>40 else 1); rip=float(np.std(f[side]-np.polyval(P,WR[side])))
    r=dict(lam=float(pk),z=float(pk/656.5-1),ew=ew,snr=float((f[WR==pk][0]-c)/rip),brk=float(L/R) if R>0 else float('nan'),c=float(c),rip=rip/c if c>0 else float('nan'))
    if d.get('bp'):
        b=np.dot(d['bp'],DB); lo=.752*pk; r['blue']=mean(WB,b,.60*pk,.715*pk)/c; pkb=float(WB[np.argmax(np.where((WB>=lo-12)&(WB<=lo+12),b,-9e9))]) ; top=mean(WB,b,lo-6,lo+6); s1=mean(WB,b,lo-60,lo-24); s2=mean(WB,b,lo+24,min(lo+50,648)); sd=(abs(WB-lo)>24)&(abs(WB-lo)<100); q=np.polyfit(WB[sd],b[sd],2); rb=float(np.std(b[sd]-np.polyval(q,WB[sd])))
        # flux ratio (H-beta + [O III]) / H-alpha: BP window .735-.772 of the line place; where that lies beyond 640 nm it is read in RP
        def lf(w,g,a,b,l0,l1,r0,r1):
            l=mean(w,g,l0,l1); q=mean(w,g,r0,r1); k=(w>=a)&(w<=b); cc=np.nanmean([l,q]); return float(np.sum(g[k]-cc)*2)
        a,bb=.735*pk-8,.772*pk+8
        fo=lf(WB,b,a,bb,a-45,a-8,bb+5,bb+30) if bb<642 else (lf(WR,f,a,bb,1,2,bb+8,bb+45) if a>=642 else float('nan'))
        r['ratio']=fo/(ew*c) if c>0 else float('nan'); r['where']='BP' if bb<642 else ('RP' if a>=642 else 'gap')
        r['o3']=(top-np.nanmean([s1,s2]))/c; r['o3s']=(top-np.nanmean([s1,s2]))/rb; r['o3off']=pkb-lo; r['uv']=mean(WB,b,404,470)/c
    return r
if __name__=='__main__':
    C={}
    for f in ('ids_controls.txt','ids_c3.txt','ids_c4.txt'):
        for l in open(f): x=l.split(); C[x[0]]=x[1:]
    T=[]
    for l in open('xp/controls.jsonl'):
        d=json.loads(l)
        if d.get('rp'): r=measure(d); r.update(cls=C[d['source_id']][0],name=C[d['source_id']][1][:20],z0=float(C[d['source_id']][4]),id=d['source_id'],G=float(C[d['source_id']][5])); r['brk']=r['brk']; T.append(r)
    json.dump(T,open('controls_measured.json','w'))
    for r in sorted(T,key=lambda r:(r['cls'],-r['ew'] if r['ew']==r['ew'] else 0)): print(f"{r['cls']:7s}{r['name']:21s}{r['G']:.1f} z0={r['z0']:.2f} lam={r['lam']:.0f} ew={r['ew']:6.0f} rest={10*r['ew']/(1+r['z']):5.0f}A snr={r['snr']:5.1f} brk={r['brk']:5.2f} rip={r['rip']:.2f} "+(f"blue={r['blue']:.2f} o3={r['o3']:5.2f} o3s={r['o3s']:5.1f} off={r['o3off']:.0f} uv={r['uv']:.2f} ratio={r['ratio']:.2f}{r['where']}" if 'blue' in r else ''))
