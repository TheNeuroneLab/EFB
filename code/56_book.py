"""G3 data. Quoted spread and cost of a 10,000 and 50,000 dollar market order, all Binance perpetuals and their spot pairs, several snapshots of the public order book. usage: 56_book.py rounds gap_seconds"""
import json,os,ssl,sys,time,urllib.request,urllib.error,http.client; import numpy as np,pandas as pd
R0=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=R0+'/data/book'; X=ssl.create_default_context(cafile='/etc/ssl/cert.pem')
def g(u):
    for k in range(3):
        try: return json.load(urllib.request.urlopen(u,context=X,timeout=30))
        except urllib.error.HTTPError as e:
            if e.code in(418,429,403,451): print('server limit',e.code); sys.exit(1)
            return None
        except Exception: time.sleep(2)
F='https://fapi.binance.com/fapi/v1/'; S='https://api.binance.com/api/v3/'
ei=g(F+'exchangeInfo'); json.dump([{k:s.get(k) for k in('symbol','contractType','status','quoteAsset','baseAsset','onboardDate')}|{'tick':next((f['tickSize'] for f in s['filters'] if f['filterType']=='PRICE_FILTER'),None)} for s in ei['symbols']],open(OUT+'/perp_info.json','w'))
si=g(S+'exchangeInfo?permissions=SPOT&showPermissionSets=false'); json.dump([{k:s.get(k) for k in('symbol','status','isMarginTradingAllowed','baseAsset','quoteAsset')} for s in si['symbols']],open(OUT+'/spot_info.json','w'))
P=[s['symbol'] for s in ei['symbols'] if s['contractType']=='PERPETUAL' and s['status']=='TRADING']; print(len(P),'perpetuals',flush=True)
def cost(side,m,usd):
    q=c=0.
    for p,v in side:
        p,v=float(p),float(v); t=min(v,(usd-c)/p); q+=t; c+=t*p
        if c>=usd*.9999: return abs(np.log(c/q/m))*1e4
    return np.nan
for r in range(int(sys.argv[1])):
    t0=time.time(); R=[]
    for nm,u in(('perp',F),('spot',S)):
        for x in g(u+'ticker/bookTicker'):
            b,a=float(x['bidPrice']),float(x['askPrice'])
            if b>0 and a>0: R.append((nm,x['symbol'],(a-b)/(a+b)*2e4,np.nan,np.nan))
    if r%2==0:
        for s in P:
            x=g(F+f'depth?symbol={urllib.request.quote(s)}&limit=100'); time.sleep(.17)
            if not x or not x['bids'] or not x['asks']: continue
            m=(float(x['bids'][0][0])+float(x['asks'][0][0]))/2; R.append(('perp_depth',s,np.nan,(cost(x['bids'],m,1e4)+cost(x['asks'],m,1e4))/2,(cost(x['bids'],m,5e4)+cost(x['asks'],m,5e4))/2))
    pd.DataFrame(R,columns=['kind','s','spread','c10k','c50k']).assign(time=int(t0)).to_csv(f'{OUT}/snap_{int(t0)}.csv',index=False); print(r,len(R),round(time.time()-t0),flush=True); time.sleep(max(0,int(sys.argv[2])-(time.time()-t0)))
