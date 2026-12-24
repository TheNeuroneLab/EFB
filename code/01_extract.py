"""Stream Binance public archives and keep features around every full hour (settlement or not).
usage: 01_extract.py {disc|conf} shard nshards threads [limit_seconds]
One .npy per contract: rows = full hours, columns = COLS. Raw files are not stored. Resumable."""
import io,zipfile,http.client,ssl,sys,os,json,hashlib,time,threading,urllib.parse
import numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HOST='data.binance.vision'; BASE='/data/futures/um/monthly'
CTX=ssl.create_default_context(cafile='/etc/ssl/cert.pem'); TL=threading.local()
OFF=[-60,-31,-16,-11,-6,-3,-2,-1,0,1,2,4,9,14,29,59]; VM=list(range(-5,5))
COLS=['t','F','n']+[f'P{h}' for h in(1,4,8)]+[f'b{o}' for o in OFF]+[f'p{o}' for o in OFF]+[f'x{o}' for o in OFF]\
    +['bo0']+[f'v{m}' for m in VM]+[f'tb{m}' for m in VM]+['vbase','tbase']+[f'Q{h}' for h in(1,4,8)]
# b: perp/index log basis (bp, last trade); p: premium index (bp); x: index log price rel. to last pre-T minute (bp)
PILOT={'BTCUSDT','ETHUSDT','DOGEUSDT','BNBUSDT','SOLUSDT','CRVUSDT','GTCUSDT','TRBUSDT','1000PEPEUSDT','WIFUSDT','APEUSDT','MASKUSDT'}
def split(s): return 'disc' if s in PILOT or int(hashlib.md5(s.encode()).hexdigest(),16)%5==0 else 'conf'
def get(path):
    for k in range(6):
        try:
            c=getattr(TL,'c',None)
            if c is None: c=TL.c=http.client.HTTPSConnection(HOST,timeout=60,context=CTX)
            c.request('GET',urllib.parse.quote(path)); r=c.getresponse(); d=r.read()
            if r.status==404: return None
            if r.status==200: return d
        except Exception: pass
        TL.c=None; time.sleep(.5*2**k)
    raise IOError(path)
def rd(path,use):
    b=get(path)
    if b is None: return None
    with zipfile.ZipFile(io.BytesIO(b)) as z: d=z.read(z.namelist()[0])
    hdr=0 if d[:1].isalpha() else None
    x=pd.read_csv(io.BytesIO(d),header=hdr,usecols=use).to_numpy(float); return x
def month(s,m):
    f=rd(f'{BASE}/fundingRate/{s}/{s}-fundingRate-{m}.zip',[0,1,2])
    if f is None or not len(f): return None
    q=lambda t,u:rd(f'{BASE}/{t}/{s}/1m/{s}-1m-{m}.zip',u)
    p=q('premiumIndexKlines',[0,4]);k=q('klines',[0,1,4,7,10]);i=q('indexPriceKlines',[0,1,4])
    if p is None or k is None or i is None: return None
    t0=int(pd.Timestamp(m+'-01').value//10**6); N=(pd.Timestamp(m+'-01')+pd.offsets.MonthBegin(1)).value//10**6; N=int((N-t0)//60000)
    def grid(a):
        o=np.full((N,a.shape[1]-1),np.nan); j=((a[:,0]-t0)//60000).astype(int); g=(j>=0)&(j<N); o[j[g]]=a[g,1:]; return o
    p=grid(p)[:,0]*1e4; k=grid(k); i=grid(i)
    with np.errstate(all='ignore'):
        b=np.log(k[:,1]/i[:,1])*1e4; bo=np.log(k[:,0]/i[:,0])*1e4; x=np.log(i[:,1])*1e4
    vol,tb=k[:,2],k[:,3]
    H=np.arange(0,N,60); R=np.full((len(H),len(COLS)),np.nan)
    R[:,0]=t0/3.6e6+np.arange(len(H))
    j=np.rint((f[:,0]-t0)/3.6e6).astype(int); g=(j>=0)&(j<len(H)); R[j[g],1]=f[g,2]*1e4; R[j[g],2]=f[g,1]
    c=3; cs=np.concatenate([[0],np.cumsum(p)]) if not np.isnan(p).any() else None
    for h in(1,4,8):
        L=60*h; w=np.arange(1,L+1)/(L*(L+1)/2); E=H[H>=L]  # weights 1..n, latest heaviest
        ix=E[:,None]+np.arange(-L,0); R[H>=L,c]=p[ix]@w; c+=1
    def at(a,o):
        ix=H+o; r=np.full(len(H),np.nan); g=(ix>=0)&(ix<N); r[g]=a[ix[g]]; return r
    for a in(b,p):
        for o in OFF: R[:,c]=at(a,o); c+=1
    x1=at(x,-1)
    for o in OFF: R[:,c]=at(x,o)-x1; c+=1
    R[:,c]=bo[H]; c+=1
    for a in(vol,tb):
        for o in VM: R[:,c]=at(a,o); c+=1
    for a in(vol,tb):
        C=np.concatenate([[0],np.nancumsum(a)]); r=np.full(len(H),np.nan); g=H>=60; r[g]=(C[H[g]-10]-C[H[g]-60])/50; R[:,c]=r; c+=1
    for h in(1,4,8):  # simple averages (1-hour contracts use equal weights)
        L=60*h; g=H>=L
        if cs is not None: R[g,c]=(cs[H[g]]-cs[H[g]-L])/L
        c+=1
    assert c==len(COLS)
    return R
if __name__=='__main__':
    part,sh,ns,th=sys.argv[1],*map(int,sys.argv[2:5]); lim=float(sys.argv[5]) if len(sys.argv)>5 else 1e9
    I=json.load(open(ROOT+'/data/inventory.json')); T=('premiumIndexKlines','klines','indexPriceKlines'); t0=time.time()
    J=[(s,sorted(m for m in I[s]['fund'] if all(m in I[s][t] for t in T))) for s in sorted(I) if split(s)==part]
    def done(s):
        f=f'{ROOT}/data/hourly/{s}.npy'
        return os.path.exists(f) and np.load(f,mmap_mode='r').shape[1]==len(COLS)   # reject files of older layouts
    only=set(os.environ.get('ONLY','').split(',')) - {''}
    J=[(s,m) for s,m in J if m and not done(s) and (not only or s in only)]
    J.sort(key=lambda a:-len(a[1])); J=J[sh::ns]; by=0; nm=0
    with ThreadPoolExecutor(th) as ex:
        for s,ms in J:
            if time.time()-t0>lim: break
            R=[r for r in ex.map(lambda m:month(s,m),ms) if r is not None]
            if R:
                A=np.concatenate(R); # t kept as hours since epoch (exact in float32)
                tmp=f'{ROOT}/data/hourly/.{s}.tmp.npy'; np.save(tmp,A.astype(np.float32)); os.replace(tmp,f'{ROOT}/data/hourly/{s}.npy')
            nm+=len(ms); by+=sum(I[s][t][m] for t in T for m in ms)
            print(f'{time.time()-t0:.0f}s {s} months={len(ms)} total_months={nm} GB={by/1e9:.2f}',flush=True)
    print('DONE',part,sh,flush=True)
