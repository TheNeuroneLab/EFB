"""G7 data. Daily archives for 30 November to 22 December 2026, same features as 01_extract.py. usage: 51_december.py shard nshards threads"""
import sys,importlib.util,json,os,time; import numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
R0=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); _s=importlib.util.spec_from_file_location('ex',R0+'/code/01_extract.py'); ex=importlib.util.module_from_spec(_s); _s.loader.exec_module(ex)
OUT=R0+'/data/december'; os.makedirs(OUT,exist_ok=True); DAYS=[str(d.date()) for d in pd.date_range('2026-11-30','2026-12-22')]; B='/data/futures/um/daily'
def day(t,s,d,u):
    try: return ex.rd(f'{B}/{t}/{s}/1m/{s}-1m-{d}.zip',u)
    except IOError: return None
def one(s,pool):
    f=f'{OUT}/{s}.npz'
    if os.path.exists(f): return 0
    a={t:[x for x in pool.map(lambda d:day(t,s,d,u),DAYS) if x is not None] for t,u in(('premiumIndexKlines',[0,4]),('klines',[0,1,4,7,10]),('indexPriceKlines',[0,1,4]))}
    if not all(a.values()): return 0
    np.savez(f,**{t:np.concatenate(v) for t,v in a.items()}); return 1
if __name__=='__main__':
    sh,ns,th=map(int,sys.argv[1:4]); I=json.load(open(R0+'/data/inventory.json')); S=sorted(s for s in I if I[s].get('klines') and max(I[s]['klines'])>='2026-11')[sh::ns]; t0=time.time(); n=0
    with ThreadPoolExecutor(th) as p:
        for i,s in enumerate(S):
            n+=one(s,p)
            if i%25==0: print(i,len(S),n,round(time.time()-t0),flush=True)
    print('done',n)
