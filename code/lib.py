import os,sys,glob,json,hashlib,re,importlib.util,numpy as np,pandas as pd
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_s=importlib.util.spec_from_file_location('ex',ROOT+'/code/01_extract.py'); ex=importlib.util.module_from_spec(_s); _s.loader.exec_module(ex)
COLS,OFF,VM,split=ex.COLS,ex.OFF,ex.VM,ex.split
CI={c:i for i,c in enumerate(COLS)}
T_NEW=(pd.Timestamp('2025-09-18 08:01').value/3.6e12)   # hours since epoch, formula change
def symbols(part=None):
    s=sorted(os.path.basename(f)[:-4] for f in glob.glob(ROOT+'/data/hourly/[!.]*.npy'))
    return [x for x in s if part in(None,'all') or split(x)==part]
def load(part,cols,settle_only=False,syms=None):
    """Long table of full hours for the requested columns (float32, column subset only)."""
    out=[]; ids=[]; S=syms or symbols(part); ix=[CI[c] for c in cols]
    for j,s in enumerate(S):
        a=np.load(f'{ROOT}/data/hourly/{s}.npy',mmap_mode='r')
        a=np.asarray(a[:,ix])if not settle_only else np.asarray(a[~np.isnan(a[:,CI['F']])][:,ix])
        out.append(a); ids.append(np.full(len(a),j,np.int16))
    A=np.concatenate(out); d={c:A[:,k] for k,c in enumerate(cols)}; d['sid']=np.concatenate(ids)
    return pd.DataFrame(d,copy=False),S
def dstr(t): return pd.to_datetime(t.astype('int64')*3600,unit='s')

# ---------- estimation ----------
def prep(part,extra=(),syms=None,settle_only=False):
    """Adds running variable R (8h-equivalent average premium), regime scale k, dead-zone centre I, settlement flag."""
    base=['t','F','n','P1','P4','P8','Q1','b-1','vbase']
    D,S=load(part,base+[c for c in extra if c not in base],settle_only,syms)
    D['set']=D.F.notna()
    if not settle_only:   # carry the interval to non-settlement hours of the same contract
        D['n']=D.groupby('sid').n.transform(lambda x:x.bfill(limit=8))
    D=D[D.n.isin([1,4,8])&(D.vbase>0)&D['b-1'].notna()&(D['b-1'].abs()<1000)].copy()
    new=D.t.values>=T_NEW; n=D.n.values
    D['new']=new
    D['R']=np.where(n==8,D.P8,np.where(n==4,D.P4,D.Q1))
    D['k']=np.where((n==8)|~new,1.,n/8); D['I']=np.where(new|(n==8),1.,n/8)
    return D,S
def ols_cl(X,y,w,*cl):
    """WLS with (multiway, Cameron-Gelbach-Miller) clustered covariance."""
    Xw=X*w[:,None]; A=np.linalg.pinv(Xw.T@X); b=A@(Xw.T@y); u=Xw*(y-X@b)[:,None]
    def meat(g):
        _,ix=np.unique(g,return_inverse=True); G=ix.max()+1
        M=np.stack([np.bincount(ix,u[:,j],G) for j in range(X.shape[1])],1); return M.T@M*G/(G-1)
    if not cl: V=u.T@u
    elif len(cl)==1: V=meat(cl[0])
    else: V=meat(cl[0])+meat(cl[1])-meat(cl[0].astype(np.int64)*10**7+cl[1].astype(np.int64))
    V=A@V@A; return b,V
def edge_frame(D,ycol,h,inner=None):
    """Stack both edges. z>0 is outside the dead zone, y signed so the formula kink is +k. Donut-free, triangular kernel."""
    o=[]
    for e,sg in((5,1),(-5,-1)):
        z=(D.R.values-D.I.values-e)*sg; q=(z<h)&(z>-min(h,inner or 5))&D[ycol].notna().values
        d=pd.DataFrame(dict(z=z[q],y=D[ycol].values[q]*sg,k=D.k.values[q],F=D.F.values[q]*sg,t=D.t.values[q],sid=D.sid.values[q],
            w0=D.w.values[q] if 'w' in D else 1.,edge=sg,set=D.set.values[q],n=D.n.values[q],new=D.new.values[q])); o.append(d)
    E=pd.concat(o,ignore_index=True); E['w']=E.w0*(1-E.z.abs()/h).clip(lower=0); return E[E.w>0]
def kink(E,by_edge=True):
    """slope change at the edge per unit of formula kink: y ~ edge x (1,z) + beta*k*max(z,0)"""
    e=(E.edge.values>0).astype(float); z=E.z.values.astype(float); o=np.ones(len(z))
    X=np.c_[o,z,e,e*z,E.k.values*np.maximum(z,0)] if by_edge and 0<e.mean()<1 else np.c_[o,z,E.k.values*np.maximum(z,0)]
    b,V=ols_cl(X,E.y.values.astype(float),E.w.values.astype(float),E.t.values,E.sid.values)
    return b[-1],np.sqrt(max(V[-1,-1],0)),len(E)

def finalize(D,keep_1h_old=False):
    """Formula replication filter at contract-month level, plus predetermined precision weights."""
    D['Fh']=(D.R+np.clip(D.I-D.R,-5,5))*np.where((D.n==8)|~D.new,1,D.n/8)
    D['ym']=(dstr(D.t).dt.year*12+dstr(D.t).dt.month).astype(np.int32)
    ok=((D.F-D.Fh).abs()<.5).where(D.set).astype(float); D['mshare']=ok.groupby([D.sid,D.ym]).transform('mean')
    D=D[(D.mshare>=.8)&~((D.n==1)&~D.new)].copy()
    # noise scale: median |basis change around non-settlement-independent minutes -3 -> -2|, previous month only
    D['dq']=(D['b-2']-D['b-3']).abs()
    s=D.groupby(['sid','ym']).dq.mean().rename('sg').reset_index(); s['ym']+=1
    D=D.merge(s,on=['sid','ym'],how='left'); D['w']=1/np.clip(D.sg,.5,None)**2
    return D[D.w.notna()].drop(columns=['dq'])

def panel(part,cols,ns=8):
    """Load selected columns of the built panel; part may be 'disc','conf' or 'all'. Contract ids are made unique."""
    ns=1 if part=='bybit' else ns
    base=['t','sid','F','R','k','I','n','new','set','w','sg','ym']; o=[]
    for a,pt in enumerate(('disc','conf') if part=='all' else (part,)):
        for i in range(ns):
            z=np.load(f'{ROOT}/data/panel/{pt}_{i}.npz'); d=pd.DataFrame({c:z[c] for c in dict.fromkeys(base+list(cols))}); d['sid']=d.sid.astype(np.int32)+a*5000; o.append(d)
    D=pd.concat(o,ignore_index=True); D['z']=(D.R-D.I); return D
def trim(x,c=300): return x.where(x.abs()<=c)
def mktadj(D,c):
    y=trim(D[c],500); w=D.w.where(y.notna(),0).astype(float); num=(y.fillna(0)*w).groupby(D.t).transform('sum'); den=w.groupby(D.t).transform('sum')
    return (y-num/den).astype(np.float32)
def stakes(D,y,lo=15,hi=195,full=False):
    """settlement-minus-control slope of y on funding beyond the edge: y ~ side x (1,z) + side x set + beta*set*k*z ; z = distance beyond the edge"""
    o=[]
    for sg in(1,-1):
        z=D.z.values*sg-5; q=(z>lo)&(z<=hi)&D[y].notna().values
        o.append(pd.DataFrame(dict(z=z[q],y=D[y].values[q]*sg,s=D.set.values[q].astype(float),k=D.k.values[q],w=D.w.values[q],t=D.t.values[q],sid=D.sid.values[q],e=float(sg>0))))
    g=pd.concat(o).astype(dict(z=float,y=float,w=float)); u=1-g.e
    X=np.c_[g.e,u,g.e*g.z,u*g.z,g.e*g.s,u*g.s,g.s*g.k*g.z]
    b,V=ols_cl(X,g.y.values,g.w.values,g.t.values,g.sid.values); r=(b[-1],V[-1,-1]**.5,int(g.s.sum())); return r
def dkink(E1,E0):
    """difference of kinks between two stacked samples (settlement minus control), joint clustering"""
    E=pd.concat([E1.assign(g=1.),E0.assign(g=0.)],ignore_index=True); e=(E.edge.values>0).astype(float); z=E.z.values.astype(float); o=np.ones(len(z)); m=E.k.values*np.maximum(z,0)
    B=np.c_[o,z,e,e*z,m]; X=np.c_[B,B*E.g.values[:,None]]
    b,V=ols_cl(X,E.y.values.astype(float),E.w.values.astype(float),E.t.values,E.sid.values); return b[-1],V[-1,-1]**.5,len(E1)
