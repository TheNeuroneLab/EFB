"""R10. One-second paths around large settlements: perpetual from daily aggregate-trade files (streamed, not stored), spot from one-second klines.
usage: 41_ticks.py events | fetch shard nshards"""
import sys,io,zipfile,http.client,ssl,threading,time,urllib.parse; from lib import *
from concurrent.futures import ThreadPoolExecutor
OUT=ROOT+'/data/ticks'; os.makedirs(OUT,exist_ok=True); CTX=ssl.create_default_context(cafile='/etc/ssl/cert.pem'); TL=threading.local(); LK=threading.Lock(); NXT=[0.]; A,B=-300,600
def get(host,path,rate=None):
    for k in range(5):
        if rate:
            with LK: w=max(0,NXT[0]-time.time()); NXT[0]=max(NXT[0],time.time())+1/rate
            time.sleep(w)
        try:
            d=getattr(TL,'c',None) or {}; TL.c=d; c=d.get(host) or http.client.HTTPSConnection(host,timeout=60,context=CTX); d[host]=c
            c.request('GET',path); r=c.getresponse(); b=r.read()
            if r.status==200: return b
            if r.status in(400,403,404): return None
            time.sleep(15 if r.status in(418,429) else 2)
        except Exception: TL.c={}; time.sleep(1+k)
    return None
def perp(s,day,Ts):
    b=get('data.binance.vision',f'/data/futures/um/daily/aggTrades/{s}/{s}-aggTrades-{day}.zip'); o={T:np.full((B-A,3),np.nan) for T in Ts}
    if b is None: return None
    z=zipfile.ZipFile(io.BytesIO(b)); keep={T:[] for T in Ts}
    with z.open(z.namelist()[0]) as f:
        hdr=b'price' in f.peek(200)[:200] if hasattr(f,'peek') else True
        for ch in pd.read_csv(f,header=0 if hdr else None,names=None if hdr else ['agg_trade_id','price','quantity','first_trade_id','last_trade_id','transact_time','is_buyer_maker'],usecols=[1,2,5,6],chunksize=500000):
            ch.columns=['p','q','t','m']; t=ch.t.values/1000.
            for T in Ts:
                k=(t>=T+A)&(t<T+B)
                if k.any(): keep[T].append(ch[k])
            if t[-1]>max(Ts)+B: break
    for T in Ts:
        if not keep[T]: continue
        g=pd.concat(keep[T]); i=np.floor(g.t.values/1000.-T).astype(int)-A; v=(g.p*g.q).values; m=g.m.astype(str).str.lower().eq('true').values
        o[T][:,1]=np.bincount(i,v,B-A); o[T][:,2]=np.bincount(i,np.where(m,-v,v),B-A); o[T][i,0]=g.p.values      # last trade in the second (rows are in time order)
    return o
def spot(s,T):
    o=np.full((B-A,3),np.nan)
    b=get('api.binance.com',f'/api/v3/klines?symbol={urllib.parse.quote(s)}&interval=1s&limit=1000&startTime={(T+A)*1000}&endTime={(T+B)*1000-1}',7.)
    for x in json.loads(b) if b else []:
        i=int(x[0]//1000-T-A)
        if 0<=i<B-A: v=float(x[7]); o[i]=[float(x[4]) if v>0 or i==0 else np.nan,v,2*float(x[10])-v]
    return o
if sys.argv[1]=='events':
    E=pd.read_csv(ROOT+'/data/spot_large/events.csv'); D=panel('conf',[]); D=D[D.set&(D.z.abs()>20)][['sid','t','n','k']]; E=E.merge(D,on=['sid','t']); E=E[(E.t%24!=0)&E.n.isin([4,8])&(E.F.abs()>5)]; E['day']=pd.to_datetime(E.t*3600,unit='s').dt.strftime('%Y-%m-%d'); E=E[E.s.map(str.isascii)]
    E=E.sample(frac=1,random_state=20261224).drop_duplicates(['s','day']).head(1200); E.to_csv(OUT+'/events.csv',index=False); print(len(E),E.s.nunique(),(E.z<0).mean(),E.F.abs().mean())
else:
    sh,ns=int(sys.argv[2]),int(sys.argv[3]); E=pd.read_csv(OUT+'/events.csv').iloc[sh::ns]; t0=time.time()
    def one(r):
        T=int(r.t)*3600; P=T+7200
        try: a=perp(r.s,r.day,[T,P])
        except Exception as e: print('fail',r.s,r.day,repr(e)[:80],flush=True); return None
        if a is None: return None
        return np.stack([a[T],spot(r.sp,T),a[P],spot(r.sp,P)]).astype('f8')
    with ThreadPoolExecutor(3) as ex: W=list(ex.map(one,E.itertuples()))
    ok=[w is not None for w in W]; np.savez_compressed(f'{OUT}/win_{sh}.npz',ix=E.index.values[ok],W=np.stack([w for w in W if w is not None])); print('DONE',sh,sum(ok),'of',len(E),round(time.time()-t0),'s')
