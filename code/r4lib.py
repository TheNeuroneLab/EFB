from lib import *
C4=ROOT+'/data/panel/r4/'
def load4(cols,floor=.5):
    D=pd.DataFrame({c:np.load(C4+c+'.npy') for c in dict.fromkeys(['t','sid','n','new','set','F','k','I','z','sg']+list(cols))}); D['part']=np.where(D.sid>=100000,'disc','conf'); D['R']=D.z+D.I; D['w']=1/np.clip(D.sg,floor,None)**2; return D
def big(D,y,lo=15,hi=195,extra=False,raw=False):
    """settlement-minus-control slope on the payment made (raw: on the premium beyond the edge)"""
    q=(D.z.abs()-5>lo)&(D.z.abs()-5<=hi)&D[y].notna(); D=D[q]; sg=np.sign(D.z.values); z=np.abs(D.z.values)-5.; e=(sg>0)*1.; u=1-e; s=D.set.values*1.; F=np.where(s>0,np.nan_to_num(D.F.values)*sg,0.) if not raw else s*z
    X=np.c_[tuple([e,u,e*z,u*z,e*s,u*s,F]+([s*z] if extra else []))].astype(float); k=np.abs(X).sum(0)>0; b,V=ols_cl(X[:,k],D[y].values.astype(float)*sg,D.w.values.astype(float),D.t.values.astype(np.int64),D.sid.values); m=int(s.sum())
    return [(b[-2],V[-2,-2]**.5,m),(b[-1],V[-1,-1]**.5,m)] if extra else (b[-1],V[-1,-1]**.5,m)
def level(D,y,lo,hi,adj=True):
    """mean unpriced amount for payments in (lo,hi], net of the control-hour line on each side"""
    p=np.abs(np.nan_to_num(D.F.values)); d=np.clip(np.abs(D.z.values)-5,0,None); S=D.set.values; sg=np.sign(np.where(S,np.nan_to_num(D.F.values),D.z.values)); v=D[y].values.astype(float)*sg; w=D.w.values.astype(float); q=S&(p>lo)&(p<=hi)&np.isfinite(v)
    if adj:
        for s in(1,-1):
            a=(np.sign(D.z.values)==s)&(d>0); c=a&~S&np.isfinite(v); X=np.c_[np.ones(c.sum()),d[c]]; W=np.sqrt(w[c])[:,None]; b=np.linalg.lstsq(X*W,v[c]*W[:,0],rcond=None)[0]; i=a&q; v[i]-=b[0]+b[1]*d[i]
    b,V=ols_cl(np.ones((q.sum(),1)),(p-v)[q],w[q],D.t.values[q].astype(np.int64),D.sid.values[q]); return b[0],V[0,0]**.5,int(q.sum())
class Out:
    def __init__(s,n): s.n=n; s.R=[]
    def add(s,b,**k): s.R.append(dict(**k,est=b[0],se=b[1],n=b[2]))
    def save(s): R=pd.DataFrame(s.R); R['t']=R.est/R.se; R.to_csv(f'{ROOT}/results/round4_{s.n}.csv',index=False); print(R.round(3).to_string())
