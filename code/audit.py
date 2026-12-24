"""Completeness of the extracted features against the archive inventory (rows expected = full hours in every eligible month)."""
from lib import *
import calendar
I=json.load(open(ROOT+'/data/inventory.json')); T=('premiumIndexKlines','klines','indexPriceKlines')
for p in('disc','conf'):
    miss=[];short=[];n=0
    for s in I:
        ms=[m for m in I[s]['fund'] if all(m in I[s][t] for t in T)]
        if split(s)!=p or not ms: continue
        n+=1; f=f'{ROOT}/data/hourly/{s}.npy'
        if not os.path.exists(f): miss.append(s); continue
        sh=np.load(f,mmap_mode='r').shape; ex_=sum(24*calendar.monthrange(int(m[:4]),int(m[5:]))[1] for m in ms)
        if sh[0]!=ex_ or sh[1]!=len(COLS): short.append((s,sh,ex_))
    print(p,'eligible',n,'missing',len(miss),'incomplete',len(short),short[:5]); print('   ',miss)
