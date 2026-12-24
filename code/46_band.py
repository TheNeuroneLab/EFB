"""R14, R15. The unpriced amount of payments above 10 bp by liquidity, sample, regime and year; the general cost model against the 2025 change."""
import sys; from lib import *; from scipy.optimize import nnls; from scipy.stats import chi2
src=open(ROOT+'/code/42_round3.py').read(); src=src[:src.index("if job=='cycle'")].replace('import sys; from lib import *; job=sys.argv[1]',''); job='band'; exec(src)
D=cache(zmax=400); D=D[D.tot.notna()&D.n.isin([1,4,8])]; sg=np.sign(np.where(D.set,np.nan_to_num(D.F),D.z)); D['y']=D.tot*sg; D['yx']=D.mx*sg; D['d']=np.clip(D.z.abs()-5,0,None)
# control-hour reversion as a line in the distance beyond the edge, by side
for v in('y','yx'):
    for s in(1,-1):
        q=(np.sign(D.z)==s)&(D.d>0); c=D[q&~D.set]; X=np.c_[np.ones(len(c)),c.d]; W=np.sqrt(c.w.values)[:,None]; b=np.linalg.lstsq(X*W,c[v].values*W[:,0],rcond=None)[0]; i=D.index[q&D.set]; D.loc[i,v]=(D.loc[i,v]-b[0]-b[1]*D.loc[i,'d']).astype(np.float32)
S=D[D.set&(D.F.abs()>.05)].copy(); S['p']=S.F.abs(); S=S[S.p<=200]; S['u']=S.p-S.y
R=[]; v=np.concatenate([np.load(f'{ROOT}/data/panel/r3_{p}_vbase.npy') for p in('conf','disc')]); i0=pd.concat([pd.DataFrame(dict(z=np.load(f'{ROOT}/data/panel/r3_{p}_z.npy'))) for p in('conf','disc')],ignore_index=True); v=v[(i0.z.abs()<=400).values]
v=v[:]; full=cache(zmax=400); q=(full.tot.notna()&full.n.isin([1,4,8])).values; S['v']=pd.Series(v[q],index=D.index if len(D)==q.sum() else None).reindex(S.index).values if len(D)==q.sum() else np.nan; print('volume matched',S.v.notna().mean())
def lev(g):                                                    # weighted mean and slope on the payment, clustered by hour and contract
    p=g.p.values.astype(float); o=np.ones(len(g)); b,V=ols_cl(o[:,None],g.u.values.astype(float),g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); m=np.average(p,weights=g.w); b2,V2=ols_cl(np.c_[o,p-m],g.u.values.astype(float),g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); return b[0],V[0,0]**.5,b2[1],V2[1,1]**.5,m,len(g)
def add(l,g): a=lev(g); R.append(dict(group=l,est=a[0],se=a[1],slope=a[2],slope_se=a[3],pay=a[4],n=a[5]))
L=S[(S.p>10)]; add('all',L); add('10-25 bp',L[L.p<=25]); add('25-70 bp',L[(L.p>25)&(L.p<=70)]); add('70-200 bp',L[L.p>70]); add('confirmation',L[L.part=='conf']); add('discovery',L[L.part=='disc'])
qs=np.nanquantile(L.v,[.2,.4,.6,.8]); qq=np.digitize(L.v,qs)
for k in range(5): add(f'volume quintile {k+1}',L[qq==k])
for l,m in(('8h',L.n==8),('4h before',(L.n==4)&~L.new),('4h after',(L.n==4)&L.new),('1h',L.n==1)): add(l,L[m])
yr=dstr(L.t).dt.year
for y in range(2020,2027): add(str(y),L[yr==y])
R=pd.DataFrame(R); R['t']=R.est/R.se; R.to_csv(ROOT+'/results/round3_band.csv',index=False); print('cutoffs',qs); print(R.round(3).to_string())
# R15: predicted regression coefficients under the concave fit
c=pd.read_csv(ROOT+'/results/round3_cost_slopes.csv'); Kx=c.F.values; Ks=np.r_[Kx[1:],200.]; sl=c.slope.values
def uf(p): return np.minimum(np.maximum(p[:,None]-Kx,0),Ks-Kx)@sl
O=[]; X0=S[S.n.isin([4,8])&(S.z.abs()>5)&(S.z.abs()<205)]; cc=X0.groupby(['sid','n']).new.nunique(); cc=set(cc[cc==2].index); X0=X0[[a in cc for a in zip(X0.sid,X0.n)]]
for lo,hi in((0,25),(15,195)):
    r={}
    for n in(4,8):
        for new in(False,True):
            g=X0[(X0.n==n)&(X0.new==new)]; sgz=np.sign(g.z.values); z=np.abs(g.z.values)-5.; k=(z>lo)&(z<=hi); g=g[k]; sgz=sgz[k]; z=z[k]; e=(sgz>0)*1.; f=g.F.values.astype(float); y=np.sign(f)*(np.abs(f)-uf(np.abs(f)))*sgz; w=np.sqrt(1/np.clip(g.sg.values,2,None)**2); r[n,new]=np.linalg.lstsq(np.c_[e,1-e,z]*w[:,None],y*w,rcond=None)[0][-1]
    for n in(4,8): O+=[dict(stat=f'general {lo}-{hi} {n}h before',v=r[n,False]),dict(stat=f'general {lo}-{hi} {n}h after',v=r[n,True]),dict(stat=f'general {lo}-{hi} {n}h ratio',v=r[n,True]/r[n,False])]
    O.append(dict(stat=f'general {lo}-{hi} did',v=(r[4,True]-r[4,False])-(r[8,True]-r[8,False])))
O=pd.DataFrame(O); O.to_csv(ROOT+'/results/round3_model_general.csv',index=False); print(O.round(3).to_string())
