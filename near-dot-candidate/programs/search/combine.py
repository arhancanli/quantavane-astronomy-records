import json,csv,collections
ff=lambda x: float(x) if x else float('nan')
M=json.load(open('main_measured.json')); S=json.load(open('second_out.json')); V=json.load(open('blind_verdicts.json')); K=json.load(open('blind_key.json')); Q={r['source_id']:r for r in csv.DictReader(open('qsoc_highz.csv'))}
v={s:V[k] for k,(s,w) in K.items()}; KN={'3887237082699390080':'J1025+1402','3875607960529510272':'J1022+0841','1340670712848310912':'J1717+3807'}
F=[]
for s,r in M.items():
    q=S[s]; r['win']=q['dot_far']>=8 and q['dot_none']>=10; r['z2']=q['z']; r['dz']=q['z']-r['z']; r['dn'],r['df']=q['dot_none'],q['dot_far']; r['eye']=v.get(s,'-'); r['known']=KN.get(s,'')
    r['ra'],r['dec'],r['l'],r['b']=[float(Q[s][k]) for k in('ra','dec','l','b')]; r['bprp']=float(Q[s]['bp_rp']); r['vb']=Q[s]['vb']; r['aen']=ff(Q[s]['aen']); r['pms'],r['pls']=ff(Q[s]['pms']),ff(Q[s]['pls'])
    r['rew']=10*r['ew']/(1+r['z'])
    r['final']=r['A'] if r['A'] not in('PASS','GREY') else ('NOBP' if not r['B'] else r['B'] if (r['eye']=='D' and r['win'] and abs(r['dz'])<=.010) else r['B'] if r['B'] in('FAR','BLUE') else 'OTHER')
if __name__=='__main__':
    json.dump(M,open('main_final.json','w')); print(collections.Counter(r['final'] for r in M.values()))
    X=[r for r in M.values() if r['final']=='OTHER']; print([(r['id'][-6:],r['eye'],r['win'],round(r['dz'],3),round(r['dn'],1),round(r['df'],1)) for r in X])
    N=[r for r in M.values() if r['final']=='NOBP']; print('no BP',len(N),'second program agrees',sum(r['win'] and abs(r['dz'])<=.01 for r in N))
    w=csv.writer(open('pos_main.csv','w')); w.writerow(['id','ra','dec'])
    L=[r for r in M.values() if r['final'] in('STRONG','CAND','NOBP','OTHER')]
    for r in L: w.writerow([r['id'],r['ra'],r['dec']])
    print('positions',len(L)); 
    for r in sorted((r for r in M.values() if r['final']=='STRONG'),key=lambda r:-r['rew']): print(r['id'],r['known'],'%.4f %.4f G=%.2f c=%.2f z=%.3f rEW=%.0f snr=%.0f blue=%.2f uv=%.2f ratio=%.2f df=%.0f'%tuple(r[k] for k in('ra','dec','G','bprp','z','rew','snr','blue','uv','ratio','df')))
