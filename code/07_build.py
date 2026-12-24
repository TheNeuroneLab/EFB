"""Analysis panel: one parquet-free .npz per sample with only the columns used in the paper (float32). usage: 07_build.py {disc|conf} shard nshards"""
import sys; from lib import *
part,sh,ns=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
S=symbols(part)[sh::ns]
EX=[f'b{o}' for o in OFF if o!=-1]+[f'x{o}' for o in OFF if o!=-1]+[f'p{o}' for o in (-1,0,4,29,59)]+['bo0']+[f'v{m}' for m in VM]+[f'tb{m}' for m in VM]+['tbase']
D,_=prep(part,EX,syms=S); D=finalize(D); D['sid']=D.sid*ns+sh
os.makedirs(ROOT+'/data/panel',exist_ok=True)
np.savez(f'{ROOT}/data/panel/{part}_{sh}.npz',names=np.array(S),**{c:D[c].values.astype(np.float32 if D[c].dtype.kind=='f' and c!='t' else D[c].dtype) for c in D.columns})
print(part,sh,len(S),len(D),int(D.set.sum()))
