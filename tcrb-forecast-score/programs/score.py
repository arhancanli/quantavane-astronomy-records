"""Scores the finished eruptions of tables/forecasts.csv. Needs only Python 3 itself.   python programs/score.py
K = factor by which the printed errors must grow so that 68.3 per cent of the weight lies inside; every case (one eruption of one star) has weight one, shared by its forecasts."""
import csv,os,math,random
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); NOW=2026.98
num=lambda s: float(s) if s else None
def read(p): return list(csv.DictReader(open(p,encoding='utf-8')))
def K(z,w):
    t=sum(w); c=0
    for a,b in sorted(zip(z,w)):
        c+=b
        if c/t>=.683-1e-9: return a
def summary(F):
    """F: list of (case, z). returns cases, weight inside one error, K, 95 per cent range by resampling the cases, chance of a resampled K of 1 or less"""
    cs=sorted({c for c,_ in F}); n=len(cs); per={c:[z for d,z in F if d==c] for c in cs}
    def k(m): # m: how often each case is drawn
        z=[];w=[]
        for c,j in zip(cs,m):
            if j: z+=per[c]; w+=[j/len(per[c])]*len(per[c])
        return K(z,w)
    inside=sum(sum(z<=1 for z in v)/len(v) for v in per.values()); res={}
    if n<=9: # every possible resampling, with its chance
        def go(i,left,m,p):
            if i==n-1: m=m+[left]; q=p/math.factorial(left)*math.factorial(n)/n**n; v=k(m); res[v]=res.get(v,0)+q; return
            for j in range(left+1): go(i+1,left-j,m+[j],p/math.factorial(j))
        go(0,n,[],1.)
    else:
        r=random.Random(1); N=60000
        for _ in range(N):
            m=[0]*n
            for _ in range(n): m[r.randrange(n)]+=1
            v=k(m); res[v]=res.get(v,0)+1/N
    def q(p):
        c=0
        for v in sorted(res):
            c+=res[v]
            if c>=p: return v
        return max(res)
    return n,inside,k([1]*n),q(.025),q(.975),sum(p for v,p in res.items() if v<=1)
def few(n,k,p=.6827): return sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1))
if __name__=='__main__':
    out=[]
    # the frozen count: first list as it stood, finished and unfinished together
    A=[x for x in read('first_run/data/forecasts.csv') if x['tier']=='P' and x['sort']=='E']; F=[];hit=opn=0; m={c:sum(x['cluster']==c for x in A) for c in {x['cluster'] for x in A}}
    for x in A:
        c,e,a=num(x['centre']),num(x['err']),num(x['actual']); z=abs(a-c)/e if a else max(0,(NOW-c)/e); F.append((x['cluster'],z)); hit+=(z<=1 and a is not None)/m[x['cluster']]; opn+=(z<=1 and a is None)/m[x['cluster']]
    n,i,k,lo,hi,p=summary(F); out.append(['frozen rule, first list, finished and unfinished',len(F),n,round(i,2),k,lo,hi,'first run']); print('frozen: %d forecasts, %d cases, inside %.3f of the weight (hits %.3f, not yet decided %.3f), K %.2f (%.2f to %.2f), chance of a resampled K up to 1: %.4f'%(len(F),n,i/n,hit/n,opn/n,k,lo,hi,p))
    # finished eruptions, corrected list, four countings
    B=[x for x in read('tables/forecasts.csv') if x['form']=='error' and x['came']]; rows=[]
    for x in B:
        c,e,a=num(x['centre']),num(x['error']),num(x['came']); rows.append((int(x['number']),x['star'],x['case'],x['printed'],a,a-c,(a-c)/e))
    print('finished, forecast with printed error:'); [print('  %2d %-22s %-48s came %.2f, %+.2f yr, %+.2f errors'%(r[0],r[2],r[3],r[4],r[5],r[6])) for r in rows]
    for u,ul in ((0,'U Sco 2010 to 2022 as one interval'),(1,'U Sco with an eruption in 2016.78')):
        for j,jl in ((0,'five dates of one fit for M31N 2008-12a as one case'),(1,'each of the five dates as its own case')):
            F=[]
            for nr,s,case,_,a,_,z in rows:
                if u and nr==20: case,z='U Sco 2016',(2016.78-2020)/2
                if not j and s=='M31N 2008-12a' and nr!=35: case='M31N 2008-12a fit of 2016'
                F.append((case,abs(z)))
            n,i,k,lo,hi,p=summary(F); out.append([ul+'; '+jl,len(F),n,round(i,2),k,lo,hi,'added later']); print('%s; %s: %d forecasts, %d cases, %.0f inside, K %.2f (%.2f to %.2f), chance of a resampled K up to 1: %.4f, chance of so few inside if the errors held: %.4f'%(ul,jl,len(F),n,i,k,lo,hi,p,few(n,2)))
    w=csv.writer(open('tables/countings.csv','w',newline='')); w.writerow('counting forecasts eruptions inside_one_error K K_low K_high when'.split()); w.writerows([a[:4]+['%.2f'%v for v in a[4:7]]+a[7:] for a in out])
    w=csv.writer(open('tables/finished.csv','w',newline='')); w.writerow('number star case printed came years_after_the_date printed_errors'.split()); w.writerows([[*r[:4],r[4],'%.2f'%r[5],'%.2f'%r[6]] for r in rows]); print('RESULT score',len(out),'countings,',len(rows),'finished forecasts')
