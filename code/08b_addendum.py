"""H9a-H9c (addendum). usage: 08b_addendum.py part"""
import sys; from lib import *; from scipy.stats import norm
part=sys.argv[1]; D=panel(part,['b-1','b0','x0']); D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx; D=D[(D.z.abs()>5)&(D.z.abs()<=200)&D.tot.notna()]
P={(y,l):stakes(D,y,lo,hi) for y in('J','mx','tot') for l,lo,hi in(('small',0,15),('large',15,195))}
# contract bootstrap for joint statistics: per-contract cross products are additive, so resample them
def moments(y,lo,hi):
    M={}
    for s,g in D.groupby('sid'):
        o=[]
        for sg in(1,-1):
            z=g.z.values*sg-5; q=(z>lo)&(z<=hi); se=g.set.values[q].astype(float); e=float(sg>0); zz=z[q].astype(float)
            X=np.c_[np.full(q.sum(),e),np.full(q.sum(),1-e),e*zz,(1-e)*zz,e*se,(1-e)*se,se*g.k.values[q]*zz]; o.append((X,g[y].values[q]*sg,g.w.values[q].astype(float)))
        X=np.concatenate([a[0] for a in o]); yy=np.concatenate([a[1] for a in o]); w=np.concatenate([a[2] for a in o]); M[s]=(X.T@(X*w[:,None]),X.T@(yy*w))
    return M
ids=np.array(sorted(D.sid.unique())); g=np.random.default_rng(20261223); W=np.stack([np.bincount(g.integers(0,len(ids),len(ids)),minlength=len(ids)) for _ in range(2000)]+[np.ones(len(ids))])
def boot(y,lo,hi):
    M=moments(y,lo,hi); A=np.stack([M[i][0] for i in ids]); B=np.stack([M[i][1] for i in ids]); return np.array([(np.linalg.pinv(np.tensordot(w,A,1))@(w@B))[-1] for w in W])
b={(y,l):boot(y,lo,hi) for y in('mx','tot') for l,lo,hi in(('small',0,15),('large',15,195))}
q=lambda x:[float(v) for v in(x[-1],*np.percentile(x[:-1],[2.5,97.5]))]
o={'estimates':{f'{y}_{l}':dict(est=v[0],se=v[1],n=v[2]) for (y,l),v in P.items()},'H9a_total_large':dict(est=P['tot','large'][0],ci=[P['tot','large'][0]-1.96*P['tot','large'][1],P['tot','large'][0]+1.96*P['tot','large'][1]],boot=q(b['tot','large'])),
 'H9b_large_minus_small':q(b['tot','large']-b['tot','small']),'spot_share_small':q(b['mx','small']/b['tot','small']),'spot_share_large':q(b['mx','large']/b['tot','large']),'H9c_share_difference':q(b['mx','large']/b['tot','large']-b['mx','small']/b['tot','small'])}
json.dump(o,open(f'{ROOT}/results/addendum_{part}.json','w'),indent=1); print(json.dumps(o,indent=1))
