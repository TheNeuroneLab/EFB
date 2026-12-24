"""Size, bias and power of the stacked kink estimator, resampling real control hours (true effect known by construction).
Each replication draws whole clock hours of control data (keeps cross-contract dependence), relabels them as settlements,
adds beta*k*funding-kink to J, and optionally perturbs the running variable. usage: 09_montecarlo.py part job"""
import sys; from lib import *; 
part,seed0=sys.argv[1],int(sys.argv[2]); NR=int(sys.argv[3])
D=panel(part,['b-1','b0']); D['J']=trim(D.b0-D['b-1']); C=D[~D.set&D.J.notna()&(D.z.abs()<20)].reset_index(drop=True); del D
C=C.sort_values('t').reset_index(drop=True); ut,st=np.unique(C.t.values,return_index=True); en=np.r_[st[1:],len(C)]
f=lambda z:np.where(z>5,z-5,np.where(z<-5,z+5,0.))
nT=len(ut)//6                      # settlement hours are about one sixth of all hours
def rep(r,beta,sig):
    g=np.random.default_rng(10_000*seed0+r); pick=g.choice(len(ut),nT,replace=False); ix=np.concatenate([np.arange(st[i],en[i]) for i in pick])
    d=C.iloc[ix].copy(); d['J']=d.J+beta*d.k*f(d.z.values)
    if sig: d['R']=d.R+g.normal(0,sig,len(d)).astype(np.float32)
    d['set']=True; b,s,_=kink(edge_frame(d,'J',10)); return b,s
out=[]
for beta in(0.,.1,.3,1.):
    for sig in((0,.25,1.) if beta==.3 else (0,)):
        r=np.array([rep(i,beta,sig) for i in range(NR)]); out+= [dict(beta=beta,sig=sig,b=x,s=y) for x,y in r]
pd.DataFrame(out).to_csv(f'{ROOT}/results/mc_{part}_{seed0}.csv',index=False); print('done',seed0)
