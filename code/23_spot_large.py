"""S2. Binance SPOT one-minute trades around large settlements of confirmation contracts. usage: 23_spot_large.py fetch | test"""
import sys,http.client,ssl,time,threading,re,urllib.parse; from lib import *
from concurrent.futures import ThreadPoolExecutor
OUT=ROOT+'/data/spot_large'; os.makedirs(OUT,exist_ok=True); H=3600000; NMAX=6000
CTX=ssl.create_default_context(cafile='/etc/ssl/cert.pem'); TL=threading.local(); LK=threading.Lock(); NXT=[0.]
def api(path,rate=22.):      # weight 2 per call, limit 6000 per minute
    for k in range(6):
        with LK: w=max(0,NXT[0]-time.time()); NXT[0]=max(NXT[0],time.time())+1/rate
        time.sleep(w)
        try:
            c=getattr(TL,'c',None) or http.client.HTTPSConnection('api.binance.com',timeout=30,context=CTX); TL.c=c
            c.request('GET','/api/v3/'+path); r=c.getresponse(); d=r.read()
            if r.status==200: return json.loads(d)
            if r.status in(400,404): return None
            print('status',r.status,flush=True); time.sleep(20 if r.status in(429,418) else 2)
        except Exception: TL.c=None; time.sleep(1+k)
    return None
def events():
    D=panel('conf',['b-1','b0','x0']); names={}
    for i in range(8):
        for j,s in enumerate(np.load(f'{ROOT}/data/panel/conf_{i}.npz')['names']): names[j*7+i if False else j]=None
    return D
def sidmap():
    m={}
    for f in glob.glob(f'{ROOT}/data/panel/conf_*.npz'):
        z=np.load(f); n=z['names']; sh=int(re.findall(r'_(\d+)\.npz',f)[0]); ns=len(glob.glob(f'{ROOT}/data/panel/conf_*.npz'))
        for j,s in enumerate(n): m[j*ns+sh]=str(s)
    return m
spot=lambda s:re.sub(r'^(1000000|10000|1000|1M)(?=[A-Z])','',s)
if __name__=='__main__' and sys.argv[1]=='fetch':
    D=panel('conf',[]); m=sidmap(); E=D[D.set&(D.z.abs()>20)&(D.z.abs()<=200)][['t','sid','z','F']].copy(); E['s']=E.sid.map(m); E['sp']=E.s.map(spot)
    ex=api('exchangeInfo?permissions=SPOT&showPermissionSets=false'); L={x['symbol'] for x in ex['symbols']}; print('spot symbols',len(L)); 
    e0=len(E); E=E[E.sp.isin(L)]; print(e0,'large settlements,',len(E),'with a Binance spot symbol,',E.s.nunique(),'contracts'); E=E.sample(min(len(E),2*NMAX),random_state=20261223)
    def one(r):
        a=int(r.t)*H-9*H-30*60000; j=api(f'klines?symbol={urllib.parse.quote(r.sp)}&interval=1m&limit=1000&startTime={a}&endTime={a+999*60000}'); o=np.full((1000,3),np.nan)
        for x in j or []:
            i=(x[0]-a)//60000
            if 0<=i<1000: o[i]=[float(x[4]),float(x[7]),float(x[10])]
        return o
    t0=time.time(); W=[]; keep=[]
    with ThreadPoolExecutor(16) as exr:
        R=list(E.itertuples())
        for b in range(0,len(R),500):
            for r,w in zip(R[b:b+500],exr.map(one,R[b:b+500])):
                if np.isfinite(w[569,0]) and np.isfinite(w[570,0]): W.append(w.astype('f8')); keep.append(r.Index)
            print(b+500,len(W),round(time.time()-t0),flush=True)
            if len(W)>=NMAX: break
    E.loc[keep].to_csv(OUT+'/events.csv',index=False); np.savez_compressed(OUT+'/win.npz',W=np.stack(W)); print('DONE',len(W),'of',len(R),'requested')
