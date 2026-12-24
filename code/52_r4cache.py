"""Cache for the fourth round: panel rows with |z|<=400 and four index benchmarks (all contracts, untreated contracts, untreated excluding itself, bitcoin)."""
from lib import *; O=[-60,-11,-1,0,1,4,59]; OUT=ROOT+'/data/panel/r4'; os.makedirs(OUT,exist_ok=True); C=[f'b{o}' for o in O]+[f'x{o}' for o in O if o!=-1]+['v-1','v0','tb0','vbase']
def one(p):
    D=panel(p,C); D['sid']+=100000*(p=='disc'); return D
D=pd.concat([one(p) for p in('conf','disc')],ignore_index=True); D=D[D.n.isin([1,4,8])].reset_index(drop=True); D['w']=1/np.clip(D.sg,.5,None)**2
_,g=np.unique(D.t.values,return_inverse=True); G=g.max()+1; un=(~D.set.values)|(D.z.abs().values<=5); keep=(D.z.abs()<=400).values
S=sum((symbols(p) for p in('disc',)),[]); btc=100000+S.index('BTCUSDT'); 
def sv(n,v): np.save(f'{OUT}/{n}.npy',np.asarray(v)[keep])
for o in O[:2]+O[3:]:
    x=D[f'x{o}'].values.astype(float); x[np.abs(x)>(500 if abs(o)<11 else 1000)]=np.nan; ok=np.isfinite(x); x0=np.where(ok,x,0); w=D.w.values*ok
    f=lambda m:(np.bincount(g,w*m*x0,G),np.bincount(g,w*m,G)); a,b=f(1.); sv(f'mall{o}',(x-a[g]/b[g]).astype(np.float32)); a,b=f(un*1.); n=np.bincount(g,ok&un,G); q=np.where(n[g]>=5,1,np.nan); sv(f'mun{o}',(x-q*a[g]/b[g]).astype(np.float32)); c=w*un; sv(f'mloo{o}',(x-q*(a[g]-c*x0)/np.maximum(b[g]-c,1e-12)).astype(np.float32))
    bt=np.full(G,np.nan); q=D.sid.values==btc; bt[g[q]]=x[q]; sv(f'mbtc{o}',(x-bt[g]).astype(np.float32)); sv(f'raw{o}',x.astype(np.float32)); sv(f'market{o}',(a/b)[g].astype(np.float32))
for c in('t','sid','n','new','set','F','k','I','z','sg','vbase','v-1','v0','tb0')+tuple(f'b{o}' for o in O): sv(c,D[c].values if D[c].dtype!=np.float64 else D[c].values.astype(np.float32))
print(keep.sum(),'untreated per hour',np.bincount(g,un,G).mean())
