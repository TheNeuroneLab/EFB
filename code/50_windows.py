"""G1, G2. Unpriced amount by payment bin, weighting, control adjustment, market adjustment, and window. usage: 50_windows.py"""
from lib import *; import itertools
OFFS=[-60,-11,-1,0,1,4,59]
C=['t','sid','F','R','k','I','n','new','set','w','sg','ym','vbase']+[f'b{o}' for o in OFFS]+[f'x{o}' for o in OFFS if o!=-1]
def build(part):
    D=panel(part,C); D['sid']=D.sid+100000*(part=='disc'); D=D.sort_values(['sid','t']).reset_index(drop=True); D['x-1']=0.
    # index and basis from this settlement to the last minute before the next one, for contracts observed at every hour in between
    x=D.x59.values.astype(float); t=D.t.values; s=D.sid.values; cs=np.r_[0,np.cumsum(np.nan_to_num(x))]; nn=np.r_[0,np.cumsum(np.isnan(x))]; i=np.arange(len(D)); n=np.nan_to_num(D.n.values).astype(int); j=np.minimum(i+n,len(D)-1); ok=(i+n<len(D))&(s[j]==s)&(t[j]==t+n)&(nn[np.minimum(i+n,len(D))]-nn[i]==0)
    D['xN']=np.where(ok,cs[np.minimum(i+n,len(D))]-cs[i],np.nan).astype(np.float32); D['bN']=np.where(ok,D['b-1'].values[j],np.nan).astype(np.float32); D['part']=part; return D
D=pd.concat([build(p) for p in('conf','disc')],ignore_index=True); print(len(D))
D=D[(D.z.abs()<=400)&D.n.isin([1,4,8])].reset_index(drop=True); D['wt']=1/np.clip(D.sg,.5,None)**2
sg=np.sign(np.where(D.set,np.nan_to_num(D.F),D.z)); d=np.clip(D.z.abs()-5,0,None).values
def move(a,b,net,cj=300,cx=500):
    """signed change of the perpetual from minute a to b; basis changes beyond cj and index changes beyond cx dropped, as in the paper, but wider for long windows"""
    J=D[f'b{b}']-D[f'b{a}']; X=D[f'x{b}']-D[f'x{a}']; J=J.where(J.abs()<=cj); X=X.where(X.abs()<=cx)
    if net:
        q=X.notna(); w=D.w.where(q,0.).astype(float); key=D.t if b!='N' else D.t.astype(np.int64)*10+D.n.astype(int); X=X-(X.fillna(0)*w).groupby(key).transform('sum')/w.groupby(key).transform('sum')
    return J.values*sg,X.values*sg
def ctl(y,w):
    y=y.copy(); S=D.set.values
    for s in(1,-1):
        q=(np.sign(D.z.values)==s)&(d>0)&np.isfinite(y); c=q&~S; X=np.c_[np.ones(c.sum()),d[c]]; W=np.sqrt(w[c])[:,None]; b=np.linalg.lstsq(X*W,y[c]*W[:,0],rcond=None)[0]; i=q&S; y[i]-=b[0]+b[1]*d[i]
    return y
P=D.F.abs().values; T=D.t.values.astype(np.int64); SID=D.sid.values; base=D.set.values&(P<=200)
BINS=[(.05,1.05),(1.05,2.5),(2.5,5),(5,10),(10,25),(25,70),(70,200),(10,200),(20,40),(10,80)]; R=[]
def lev(u,q,w,**k):
    q=q&np.isfinite(u)
    if q.sum()<100: return
    o=np.ones((q.sum(),1)); b,V=ols_cl(o,u[q],w[q],T[q],SID[q]); m=np.average(P[q],weights=w[q]); b2,V2=ols_cl(np.c_[o,P[q]-m],u[q],w[q],T[q],SID[q]); R.append(dict(**k,est=b[0],se=V[0,0]**.5,slope=b2[1],slope_se=V2[1,1]**.5,pay=m,n=int(q.sum())))
W={'weighted':D.wt.values.astype(float),'equal':np.ones(len(D))}
# G1
for net,(wn,w),adj in itertools.product((0,1),W.items(),(0,1)):
    J,X=move(-1,0,net); y=J+X; hj=J.copy()
    if adj: y=ctl(y,w); hj=ctl(hj,w)
    for lo,hi in BINS:
        for pt in('conf','both'):
            q=base&(P>lo)&(P<=hi)&((D.part.values==pt)|(pt=='both')); kw=dict(test='G1',weights=wn,net=net,ctl=adj,part=pt,lo=lo,hi=hi); lev(P-y,q,w,gain='unhedged',**kw); lev(P-hj,q,w,gain='hedged',**kw)
pd.DataFrame(R).to_csv(ROOT+'/results/round4_g1.csv',index=False); g1=len(R)
# G2
for a,b in itertools.product((-60,-11,-1),(0,1,4,59,'N')):
    J,X=move(a,b,1,1000 if b=='N' else 300,3000 if b=='N' else 1000 if b==59 or a==-60 else 500)
    for wn,w in W.items():
        for adj in(0,1):
            y=J+X; y=ctl(y,w) if adj else y
            for lo,hi in BINS[4:8]: lev(P-y,base&(P>lo)&(P<=hi),w,test='G2',start=a,end=b,weights=wn,ctl=adj,lo=lo,hi=hi)
pd.DataFrame(R[g1:]).to_csv(ROOT+'/results/round4_g2.csv',index=False)
G=pd.DataFrame(R[:g1]); print(G[(G.part=='both')&(G.gain=='unhedged')].pivot_table(index=['lo','hi'],columns=['net','ctl','weights'],values=['est','se']).round(2).to_string())
G=pd.DataFrame(R[g1:]); print(G[G.ctl==1].assign(v=lambda x:x.est.round(1).astype(str)+' ('+x.se.round(1).astype(str)+')').pivot(index=['weights','lo','hi','start'],columns='end',values='v').to_string()); print(G[(G.lo==10)&(G.hi==200)&(G.ctl==1)].round(3).to_string())
