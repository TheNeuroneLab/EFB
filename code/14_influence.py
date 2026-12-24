"""Who carries the precision weight? Contract-level influence on the stacked kink, equal-contract aggregation, capped weights."""
import sys; from lib import *
part=sys.argv[1]; ns=8; D=panel(part,['b-1','b0']); D['J']=trim(D.b0-D['b-1']); S=D[D.set]; del D
nm={}
for i in range(ns):
    z=np.load(f'{ROOT}/data/panel/{part}_{i}.npz'); [nm.__setitem__(j*ns+i,s) for j,s in enumerate(z['names'])]
E=edge_frame(S,'J',10); full=kink(E); W=E.groupby('sid').w.sum().sort_values(ascending=False); sh=W/W.sum(); print('kink',full,'effective contracts',1/(sh**2).sum()); print('top weights',[(nm[i],round(v,3)) for i,v in sh.head(12).items()])
e=(E.edge.values>0).astype(float); z=E.z.values.astype(float); X=np.c_[np.ones(len(z)),z,e,e*z,E.k.values*np.maximum(z,0)]; w=E.w.values.astype(float); y=E.y.values.astype(float)
_,ix=np.unique(E.sid.values,return_inverse=True); u=np.unique(E.sid.values); XX=np.zeros((len(u),5,5)); Xy=np.zeros((len(u),5))
for a in range(5):
    Xy[:,a]=np.bincount(ix,X[:,a]*w*y)
    for b in range(5): XX[:,a,b]=np.bincount(ix,X[:,a]*w*X[:,b])
A,B=XX.sum(0),Xy.sum(0); loo=np.array([np.linalg.solve(A-XX[i],B-Xy[i])[-1] for i in range(len(u))]); o=np.argsort(-np.abs(loo-full[0]))
print('leave-one-out range',loo.min(),loo.max(),'| most influential',[(nm[u[i]],round(loo[i],3),round(sh[u[i]],3)) for i in o[:8]])
R=[dict(test='baseline',est=full[0],se=full[1])]
for c in(1.,2.,3.,5.):   # raise the floor on the noise scale, i.e. cap the weight of quiet contracts
    T=S.copy(); T['w']=1/np.clip(T.sg,c,None)**2; k=kink(edge_frame(T,'J',10)); R.append(dict(test=f'noise floor {c:g} bp',est=k[0],se=k[1]))
T=S[S.sg>1]; k=kink(edge_frame(T,'J',10)); R.append(dict(test='exclude contracts-months with noise below 1 bp',est=k[0],se=k[1]))
R=pd.DataFrame(R); R['t']=R.est/R.se; R.to_csv(f'{ROOT}/results/influence_{part}.csv',index=False); print(R.round(3).to_string()); json.dump(dict(eff=float(1/(sh**2).sum()),loo=[float(loo.min()),float(loo.max())],top=[(nm[i],float(v)) for i,v in sh.head(5).items()]),open(f'{ROOT}/results/influence_{part}.json','w'))
