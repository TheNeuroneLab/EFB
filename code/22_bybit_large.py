"""S1. Bybit, all listed linear USDT contracts, large settlements selected on funding only.
usage: 22_bybit_large.py funding | fetch shard nshards"""
import sys,importlib.util; from lib import ROOT,np,pd,json,os
_s=importlib.util.spec_from_file_location('by',ROOT+'/code/06_bybit.py'); by=importlib.util.module_from_spec(_s); _s.loader.exec_module(by)
from concurrent.futures import ThreadPoolExecutor
OUT=ROOT+'/data/bybit_large'; os.makedirs(OUT,exist_ok=True); A0,A1=by.A0,by.A1; H=3600000; NMAX=9000
def funding(s):
    F=[]; e=A1-1
    while True:
        r=by.api(f'funding/history?category=linear&symbol={s}&limit=200&startTime={A0}&endTime={e}',50.)
        F+=[(int(x['fundingRateTimestamp']),float(x['fundingRate'])*1e4) for x in r]
        if len(r)<200: break
        e=min(t for t,_ in F)-1
        if e<=A0: break
    F=sorted(set(F)); return [(s,t,f,(t-F[i-1][0])/H if i else np.nan) for i,(t,f) in enumerate(F)]
def win(kind,s,col,a):
    o=np.full((1000,len(col)),np.nan)
    for x in by.api(f'{kind}?category=linear&symbol={s}&interval=1&limit=1000&start={a}&end={a+999*60000}',17.):
        i=(int(x[0])-a)//60000
        if 0<=i<1000: o[i]=[float(x[c]) for c in col]
    return o
if __name__=='__main__':
    if sys.argv[1]=='funding':
        L=[]; c=''
        import urllib.parse
        # instrument list; the ticker list holds every contract listed today
        L=sorted(x['symbol'] for x in by.api('tickers?category=linear') if x['symbol'].endswith('USDT')); print(len(L),'contracts listed')
        q=lambda s:funding(urllib.parse.quote(s))
        with ThreadPoolExecutor(24) as ex: R=[r for x in ex.map(q,L) for r in x]
        D=pd.DataFrame(R,columns=['s','T','F','n']); D.to_csv(OUT+'/funding.csv.gz',index=False)
        D=D[D.n.isin([4,8])&(D['T']%H==0)&(D['T']>=A0+16*H)&(D['T']<A1-2*H)]; I=D.n/8; z=D.F-I; D['zf']=z                      # paid rate beyond the edge equals F-I
        E=D[(z.abs()>15)&(z.abs()<=195)]; print(D.s.nunique(),'contracts',len(D),'settlements;',len(E),'large on',E.s.nunique(),'contracts; positive share',round((E.zf>0).mean(),3))
        if len(E)>NMAX: E=E.sample(NMAX,random_state=20261223)
        E.sort_values(['s','T']).to_csv(OUT+'/events.csv',index=False); print(len(E),'events kept')
    else:
        sh,ns=int(sys.argv[2]),int(sys.argv[3]); E=pd.read_csv(OUT+'/events.csv').iloc[sh::ns]; import time; t0=time.time()
        def one(r):
            a=int(r['T'])-15*H-30*60000
            try: p=win('premium-index-price-kline',r['s'],[4],a); k=win('kline',r['s'],[4,6],a); i=win('index-price-kline',r['s'],[4],a)
            except IOError as e: print('skip',e,flush=True); return None
            return np.c_[p*1e4,(np.log(k[:,:1]/i)*1e4),np.log(i)*1e4,k[:,1:]]
        with ThreadPoolExecutor(12) as ex: W=list(ex.map(one,[r for _,r in E.iterrows()]))
        ok=[w is not None for w in W]; np.savez_compressed(f'{OUT}/win_{sh}.npz',ix=E.index.values[ok],W=np.stack([w for w in W if w is not None])); print('DONE',sh,sum(ok),'of',len(E),round(time.time()-t0),'s')
