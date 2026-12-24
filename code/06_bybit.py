"""Second venue: Bybit linear perpetuals via the public v5 API. Same feature layout logic as Binance, reduced columns.
usage: 06_bybit.py shard nshards threads"""
import http.client,ssl,json,time,sys,os,gzip,threading,numpy as np
from concurrent.futures import ThreadPoolExecutor
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=ROOT+'/data/bybit'; os.makedirs(OUT,exist_ok=True)
CTX=ssl.create_default_context(cafile='/etc/ssl/cert.pem'); TL=threading.local(); LK=threading.Lock(); NXT=[0.]
A0,A1=1727740800000,1759276800000            # 2024-10-01 .. 2025-10-01 UTC
def api(path,rate=14.):                       # per-process pacing: total stays far below the public limit (600 per 5 s)
    for k in range(8):
        with LK: w=max(0,NXT[0]-time.time()); NXT[0]=max(NXT[0],time.time())+1/rate
        time.sleep(w)
        try:
            c=getattr(TL,'c',None) or http.client.HTTPSConnection('api.bybit.com',timeout=30,context=CTX); TL.c=c
            c.request('GET','/v5/market/'+path,headers={'Accept-Encoding':'gzip'}); r=c.getresponse(); d=r.read()
            if r.getheader('Content-Encoding')=='gzip': d=gzip.decompress(d)
            j=json.loads(d)
            if j['retCode']==0: return j['result']['list']
            time.sleep(2)
        except Exception: TL.c=None; time.sleep(1+k)
    raise IOError(path)
def universe():
    L=api('tickers?category=linear'); L=[x for x in L if x['symbol'].endswith('USDT')]
    L.sort(key=lambda x:-float(x['turnover24h'] or 0)); out=[]
    for x in L:                               # most traded contracts that already existed at the start of the window
        r=api(f"kline?category=linear&symbol={x['symbol']}&interval=D&limit=2&start={A0-86400000}&end={A0}")
        if r and float(r[-1][6])>0: out.append(x['symbol'])
        if len(out)==60: break
    return out
def series(kind,s,col,ex):
    N=(A1-A0)//60000; a=np.full((N,len(col)),np.nan)
    def f(b):
        for x in api(f'{kind}?category=linear&symbol={s}&interval=1&limit=1000&start={b}&end={b+999*60000}'):
            i=(int(x[0])-A0)//60000
            if 0<=i<N: a[i]=[float(x[c]) for c in col]
    list(ex.map(f,range(A0,A1,60000000))); return a
def one(s,ex):
    F={}; e=A1
    while True:
        r=api(f'funding/history?category=linear&symbol={s}&limit=200&startTime={A0}&endTime={e}')
        if not r: break
        for x in r: F[int(x['fundingRateTimestamp'])]=float(x['fundingRate'])*1e4
        e2=min(int(x['fundingRateTimestamp']) for x in r)-1
        if len(r)<200 or e2<=A0: break
        e=e2
    p=series('premium-index-price-kline',s,[4],ex)[:,0]*1e4; k=series('kline',s,[4,6],ex); i=series('index-price-kline',s,[4],ex)[:,0]
    H=np.arange(0,len(p),60); T=np.array(sorted(F)); j=(T-A0)//3600000; g=(j>=0)&(j<len(H))&(T%3600000==0)
    f=np.full(len(H),np.nan); f[j[g]]=[F[t] for t in T[g]]
    np.savez_compressed(f'{OUT}/{s}.npz',F=f,p=p.astype('f4'),b=(np.log(k[:,0]/i)*1e4).astype('f4'),x=(np.log(i)*1e4).astype('f8'),v=k[:,1].astype('f4'))
if __name__=='__main__':
    sh,ns,th=map(int,sys.argv[1:4]); u=OUT+'/universe.json'
    if sh==-1: json.dump(universe(),open(u,'w')); print(json.load(open(u))); sys.exit()
    U=[s for s in json.load(open(u))][sh::ns]; t0=time.time()
    with ThreadPoolExecutor(th) as ex:
        for s in U:
            if os.path.exists(f'{OUT}/{s}.npz'): continue
            one(s,ex); print(f'{time.time()-t0:.0f}s {s}',flush=True)
    print('DONE',sh)
