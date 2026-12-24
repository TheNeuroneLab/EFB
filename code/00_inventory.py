import urllib.request,urllib.parse,re,json
from concurrent.futures import ThreadPoolExecutor
E='https://s3-ap-northeast-1.amazonaws.com/data.binance.vision?'
def ls(p,delim='/'):
    out=[];mk=''
    while True:
        u=E+urllib.parse.urlencode(dict(delimiter=delim,prefix=p,marker=mk))
        for k in range(5):
            try: d=urllib.request.urlopen(u,timeout=30).read().decode();break
            except Exception: d=''
        pre=re.findall(r'<CommonPrefixes><Prefix>([^<]*)',d); keys=re.findall(r'<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>',d)
        out+=pre or keys
        if '<IsTruncated>true' not in d: return out
        m=re.findall(r'<NextMarker>([^<]*)',d); mk=m[0] if m else (pre[-1] if pre else keys[-1][0])
R='data/futures/um/monthly/'
syms=[x.split('/')[-2] for x in ls(R+'premiumIndexKlines/')]
syms=[s for s in syms if s.endswith(('USDT','USDC'))and '_' not in s]
def f(s):
    o={}
    for t in('premiumIndexKlines','klines','indexPriceKlines'):
        o[t]={k.split('-1m-')[1][:7]:int(z) for k,z in ls(R+f'{t}/{s}/1m/') if k.endswith('.zip')}
    o['fund']=[k[-11:-4] for k,z in ls(R+f'fundingRate/{s}/') if k.endswith('.zip')]
    return s,o
with ThreadPoolExecutor(40) as e: I=dict(e.map(f,syms))
json.dump(I,open('inv.json','w'))
sm=[(s,m) for s,o in I.items() for m in o['fund'] if all(m in o[t] for t in('premiumIndexKlines','klines','indexPriceKlines'))]
tot={t:sum(I[s][t][m] for s,m in sm)/1e9 for t in('premiumIndexKlines','klines','indexPriceKlines')}
print(len(syms),len(sm),tot,min(m for _,m in sm),max(m for _,m in sm))
import collections;print(sorted(collections.Counter(m[:4] for _,m in sm).items()))
