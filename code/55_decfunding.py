"""G7 data. Funding rates paid 30 November to 22 December 2026 from the public Binance futures API, one request per contract."""
import json,os,ssl,sys,time,urllib.request,urllib.error; import numpy as np
R0=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=R0+'/data/december_funding'; C=ssl.create_default_context(cafile='/etc/ssl/cert.pem')
I=json.load(open(R0+'/data/inventory.json')); S=sorted(s for s in I if I[s].get('klines') and max(I[s]['klines'])>='2026-11'); a,b=1796000400000//3600000*3600000,0
import datetime as dt
a=int(dt.datetime(2026,11,30,tzinfo=dt.timezone.utc).timestamp()*1000); b=int(dt.datetime(2026,12,23,tzinfo=dt.timezone.utc).timestamp()*1000)
import threading; from concurrent.futures import ThreadPoolExecutor
LK=threading.Lock(); NXT=[0.]; ST=[0,0]
def one(s):
    f=f'{OUT}/{s}.npy'
    if os.path.exists(f) or ST[1]: return
    for k in range(3):
        with LK: w=max(0,NXT[0]-time.time()); NXT[0]=max(NXT[0],time.time())+.72      # below the public limit of 500 requests in five minutes
        time.sleep(w)
        try: r=json.load(urllib.request.urlopen(f'https://fapi.binance.com/fapi/v1/fundingRate?symbol={urllib.request.quote(s)}&startTime={a}&endTime={b}&limit=1000',context=C,timeout=30)); break
        except urllib.error.HTTPError as e:
            print(s,e.code,flush=True)
            if e.code in(418,429,451,403): ST[1]=1
            return
        except Exception: continue
    else: print('failed',s,flush=True); return
    np.save(f,np.array([[x['fundingTime'],float(x['fundingRate'])] for x in r],float).reshape(-1,2)); ST[0]+=1
    if ST[0]%100==0: print(ST[0],flush=True)
with ThreadPoolExecutor(6) as ex: list(ex.map(one,S))
print('done',len(os.listdir(OUT)),'stopped by the server' if ST[1] else '')
