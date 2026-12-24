import json,urllib.request,urllib.parse,re,time
V=[('01331',o) for o in ('001','002','003','104')]+[('06456',o) for o in ('001','002','003','004','005','015')]+[('09256',o) for o in ('006','007','008','009','010','011','012','013')]+[('12492','001')]
R={}
for p,o in V:
    keys=[]
    for pre in (f'jwst/public/jw{p}/L3/t/o{o}/',f'jwst/public/jw{p}/jw{p}{o}001/'):
        x=urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/?'+urllib.parse.urlencode({'list-type':2,'prefix':pre,'max-keys':1000}),timeout=60).read().decode()
        keys+=[(a,int(b)) for a,b in re.findall(r'<Key>(.*?)</Key>.*?<Size>(\d+)</Size>',x)]
        if '<IsTruncated>true' in x: print('TRUNCATED',pre)
    R[p+o]=keys; g=lambda s:[(a.split('/')[-1].split('seg')[-1][:40],round(b/1e6)) for a,b in keys if a.endswith(s) and b>2e6]
    print(p,o,'x1dints',g('x1dints.fits'),'| rateints',[b for a,b in g('rateints.fits')],'| calints',[b for a,b in g('calints.fits')]); time.sleep(.3)
json.dump(R,open('data/s3_keys.json','w'))
