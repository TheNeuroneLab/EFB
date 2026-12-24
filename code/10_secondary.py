"""Secondary analyses. usage: 10_secondary.py part job"""
import sys; from lib import *; from scipy.stats import norm
part,job=sys.argv[1:3]; R=[]
def add(**k): b=k.pop('b'); R.append(dict(k,est=b[0],se=b[1],n=b[2]))
def J(D): D['J']=trim(D.b0-D['b-1']); return D
if job=='sens':     # bandwidth, donut, weights, trimming, polynomial, side
    D=J(panel(part,['b-1','b0','p-1','p0'])); S,C=D[D.set],D[~D.set]
    for h in(3,4,5,6,8,10,12,15,20):
        for l,X in(('set',S),('ctl',C)): add(test='bandwidth',v=h,sample=l,b=kink(edge_frame(X,'J',h)))
    for d in(.25,.5,1.,1.5):
        E=edge_frame(S,'J',10); add(test='donut',v=d,sample='set',b=kink(E[E.z.abs()>d]))
    E=edge_frame(S,'J',10)
    for e in(1,-1): add(test='edge',v=e,sample='set',b=kink(E[E.edge==e]))
    for q in(50,100,1000): X=S.assign(Y=trim(S.b0-S['b-1'],q)); add(test='trim',v=q,sample='set',b=kink(edge_frame(X,'Y',10)))
    add(test='unweighted',v=0,sample='set',b=kink(edge_frame(S.assign(w=1.),'J',10)))
    z=E.z.values.astype(float); e=(E.edge>0).values.astype(float); m=np.maximum(z,0); o=np.ones(len(z))
    X=np.c_[o,z,z**2,e,e*z,e*z**2,E.k.values*m,m**2]; b,V=ols_cl(X,E.y.values.astype(float),E.w.values.astype(float),E.t.values,E.sid.values); add(test='quadratic',v=2,sample='set',b=(b[-2],V[-2,-2]**.5,len(E)))
    S2=S.assign(Y=trim(S.p0-S['p-1'])); add(test='premium index outcome',v=0,sample='set',b=kink(edge_frame(S2,'Y',10))); C2=C.assign(Y=trim(C.p0-C['p-1'])); add(test='premium index outcome',v=0,sample='ctl',b=kink(edge_frame(C2,'Y',10)))
    Ff=S.assign(Y=S.F); add(test='first stage',v=0,sample='set',b=kink(edge_frame(Ff,'Y',10)))
    D['hr']=D.t%24; c=D.hr.isin([4,12,20]); add(test='same clock 4h pays',v=0,sample='set',b=kink(edge_frame(D[c&(D.n==4)&D.set],'J',10))); add(test='same clock 8h no pay',v=0,sample='ctl',b=kink(edge_frame(D[c&(D.n==8)&~D.set],'J',10)))
if job=='false':    # false-edge randomisation (dead-zone interior and shifted edges), settlement and control hours
    D=J(panel(part,['b-1','b0']))
    for l,X in(('set',D[D.set]),('ctl',D[~D.set])):
        zv=X.z.values.astype(float); y=X.J.values.astype(float); ok=~np.isnan(y); w0=X.w.values.astype(float); k=X.k.values; t=X.t.values; s=X.sid.values
        for c in np.round(np.arange(-14,14.01,.5),2):
            q=ok&(np.abs(zv-c)<2.5); u=zv[q]-c; W=w0[q]*(1-np.abs(u)/2.5); sg=1
            Z=np.c_[np.ones(q.sum()),u,k[q]*np.maximum(u,0)]; b,V=ols_cl(Z,y[q],W,t[q],s[q]); add(test='edge scan',v=c,sample=l,b=(b[-1],V[-1,-1]**.5,int(q.sum())))
if job=='path':     # event-time path of the cumulative basis and index kinks relative to T-11
    cols=[f'b{o}' for o in OFF]; D=panel(part,cols)
    for l,X in(('set',D[D.set]),('ctl',D[~D.set])):
        for o in OFF:
            if o==-1: continue
            add(test='path basis vs T-1',v=o,sample=l,b=kink(edge_frame(X.assign(Y=trim(X[f'b{o}']-X['b-1'])),'Y',10)))
if job=='pathS':    # same path at large payments
    cols=[f'b{o}' for o in OFF]; D=panel(part,cols); 
    for o in OFF:
        if o==-1: continue
        D['Y']=trim(D[f'b{o}']-D['b-1'],500); add(test='large path',v=o,sample='diff',b=stakes(D,'Y'))
if job=='size':
    D=J(panel(part,['b-1','b0','x0'])); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx
    for lo,hi in((0,3),(3,7),(7,15),(15,30),(30,60),(60,195)):
        for y in('J','mx','tot'): add(test=f'size {y}',v=lo,sample=f'{lo}-{hi}',b=stakes(D,y,lo,hi))
if job=='pathT':    # total (market-adjusted perpetual) and index path at large payments, sign asymmetry
    D=panel(part,[f'b{o}' for o in OFF]+[f'x{o}' for o in OFF if o!=-1])
    for o in OFF:
        if o==-1: continue
        D['X']=mktadj(D,f'x{o}'); D['Y']=trim(D[f'b{o}']-D['b-1'],500)+D.X
        for y,l in(('Y','total'),('X','index')): add(test='large path '+l,v=o,sample='diff',b=stakes(D,y))
if job=='sign':     # positive versus negative funding
    D=J(panel(part,['b-1','b0','x0'])); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx
    for l,q in(('F>0',D.z>0),('F<0',D.z<0)):
        for y in('J','mx','tot'):
            for lo,hi in((0,15),(15,195)): add(test=y,v=lo,sample=l,b=stakes(D[q],y,lo,hi))
if job=='density':  # density of the running variable: kink at the edges in settlement hours, relative to control hours of the same contracts
    D=panel(part,['vbase']); D=D[D.n>1]; w=.25; bs=np.arange(-15,15+w,w); mid=bs[:-1]+w/2
    # hour-block counts give the covariance of the log-count profile
    for l,X in(('set',D[D.set]),('ctl',D[~D.set])):
        b=np.digitize(X.z.values,bs)-1; g=(b>=0)&(b<len(mid)); wk=(X.t.values[g]//168).astype(int); wk-=wk.min(); M=np.zeros((wk.max()+1,len(mid))); np.add.at(M,(wk,b[g]),1); M=M[M.sum(1)>0]
        def slope(c):
            y=np.log(c/c.sum()/w); o=[]
            for sg in(1,-1):
                u=(mid-5*sg)*sg; q=(np.abs(u)<5); k=1-np.abs(u[q])/5; Z=np.c_[np.ones(q.sum()),u[q],np.maximum(u[q],0)]; o.append(np.linalg.lstsq(Z*np.sqrt(k)[:,None],y[q]*np.sqrt(k),rcond=None)[0][-1])
            return np.array(o)
        e=slope(M.sum(0)); r=np.random.default_rng(1); B=np.array([slope(M[r.integers(0,len(M),len(M))].sum(0)+1e-9) for _ in range(500)])
        for j,n in enumerate(('upper','lower')): add(test='log density kink',v=j,sample=l+' '+n,b=(e[j],B[:,j].std(),int(g.sum())))
        if l=='set': eS,BS=e,B
    r=eS-e; 
    for j,n in enumerate(('upper','lower')): add(test='log density kink',v=j,sample='difference '+n,b=(r[j],np.sqrt(BS[:,j].std()**2+B[:,j].std()**2),0))
if job=='covar':    # predetermined covariates should have no kink at the edges
    D=panel(part,['b-1','vbase','x-60','b-60','p-1','tbase']); D['lv']=np.log(D.vbase); D['ret']=trim(-D['x-60'],1000); D['vol']=D.sg.astype(float); D['ti']=2*D.tbase/D.vbase-1; D['hr']=(D.t%24).astype(float)
    for y,nm,sgn in(('lv','log base volume',0),('vol','lagged noise scale',0),('ret','index return, previous hour',1),('ti','taker imbalance, previous hour',1),('hr','hour of day',0)):
        for l,X in(('set',D[D.set]),('ctl',D[~D.set])):
            E=edge_frame(X,y,10); 
            if not sgn: E['y']*=E.edge
            sd=X[y].std(); b=kink(E); add(test=nm,v=0,sample=l,b=(b[0]/sd,b[1]/sd,b[2]))
        E1,E0=edge_frame(D[D.set],y,10),edge_frame(D[~D.set],y,10)
        if not sgn: E1['y']*=E1.edge; E0['y']*=E0.edge
        b=dkink(E1,E0); add(test=nm,v=0,sample='difference',b=(b[0]/sd,b[1]/sd,b[2]))
if job=='adj':      # composition: contract effects, clock-hour effects, covariates interacted with side and distance
    D=J(panel(part,['b-1','b0','vbase','x0'])); D['mx']=mktadj(D,'x0'); D['lv']=np.log(D.vbase); D=D[D.J.notna()&(D.z.abs()<15)]
    for v in('lv','sg'): D[v]=((D[v]-D[v].mean())/D[v].std()).astype(np.float32)
    for l,X in(('set',D[D.set]),('ctl',D[~D.set].sample(frac=.5,random_state=1))):
        for y in('J','mx'):
            E=edge_frame(X[X[y].notna()].assign(k2=0),y,10); o=[]
            for e,sg in((5,1),(-5,-1)):
                z=(X.z.values-e)*sg; q=(z<10)&(z>-5)&X[y].notna().values&((1-np.abs(z)/10)*X.w.values>0); o.append(X.loc[q,['lv','sg']].values)
            c=np.concatenate(o).astype(float); z=E.z.values.astype(float); e=(E.edge.values>0).astype(float); w=E.w.values.astype(float); m=np.maximum(z,0); yv=E.y.values.astype(float)
            A=np.c_[e,z,e*z,c,c*z[:,None],E.k.values*m]; g=E.sid.values*2+(E.edge.values>0); _,ix=np.unique(g,return_inverse=True); sw=np.bincount(ix,w)
            dm=lambda v:v-(np.bincount(ix,w*v)/sw)[ix]
            b,V=ols_cl(np.stack([dm(A[:,j]) for j in range(A.shape[1])],1),dm(yv),w,E.t.values,E.sid.values); add(test='contract-side effects + covariates '+y,v=0,sample=l,b=(b[-1],V[-1,-1]**.5,len(E)))
            _,it=np.unique(E.t.values*2+(E.edge.values>0),return_inverse=True); st=np.bincount(it,w); dt=lambda v:v-(np.bincount(it,w*v)/st)[it]
            B=np.c_[z,e*z,E.k.values*m]; b,V=ols_cl(np.stack([dt(B[:,j]) for j in range(3)],1),dt(yv),w,E.t.values,E.sid.values); add(test='settlement-time-side effects '+y,v=0,sample=l,b=(b[-1],V[-1,-1]**.5,len(E)))
if job=='shape':
    D=J(panel(part,['b-1','b0','x0'])); D['mx']=mktadj(D,'x0'); D['Fh']=np.where(D.set,D.F,(D.R+np.clip(D.I-D.R,-5,5))*D.k)
    bins=[-195,-120,-80,-60,-45,-35,-28,-22,-18,-15,-12,-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,0,1,2,3,4,5,6,7,8,9,10,12,15,18,22,28,35,45,60,80,195]
    D['bin']=pd.cut(D.z,bins,labels=False); D=D[D.bin.notna()&D.J.notna()&D.mx.notna()]
    for (b,s),g in D.groupby(['bin','set']):
        w=g.w.values.astype(float); r=dict(bin=b,sample='set' if s else 'ctl',N=len(g),z=np.average(g.z,weights=w),F=np.average(g.Fh,weights=w))
        for y in('J','mx'):
            m=np.average(g[y].astype(float),weights=w); u=pd.Series(w*(g[y].values-m)).groupby(g.t.values).sum(); r[y]=m; r[y+'_se']=np.sqrt((u**2).sum())/w.sum()
        R.append(r)
if job=='mod':
    D=J(panel(part,['b-1','b0','vbase'])); S=D[D.set].copy(); S['yr']=dstr(S.t).dt.year
    for v in('vbase','sg'):
        q=pd.qcut(S[v],5,labels=False)
        for i in range(5): add(test='q '+v,v=i+1,sample=f'{S[v][q==i].median():.4g}',b=kink(edge_frame(S[q==i],'J',10)))
    for y in sorted(S.yr.unique()): add(test='year',v=y,sample='set',b=kink(edge_frame(S[S.yr==y],'J',10)))
    for h in(0,4,8,12,16,20): add(test='clock',v=h,sample='set',b=kink(edge_frame(S[S.t%24==h],'J',10)))
    for n in(1,4,8): add(test='interval',v=n,sample='set',b=kink(edge_frame(S[S.n==n],'J',10)))
if job=='flow':
    D=panel(part,[f'v{m}' for m in VM]+[f'tb{m}' for m in VM]+['vbase'])
    for m in VM:
        D['rv']=(D[f'v{m}']/D.vbase).clip(0,50); D['sf']=((2*D[f'tb{m}']-D[f'v{m}'])/D[f'v{m}'].where(D[f'v{m}']>0))
        for l,X in(('set',D[D.set]),('ctl',D[~D.set])):
            E=edge_frame(X,'rv',10); E['y']*=E.edge; add(test='rel volume',v=m,sample=l,b=kink(E)); add(test='taker imbalance',v=m,sample=l,b=kink(edge_frame(X,'sf',10)))
        add(test='taker imbalance large',v=m,sample='diff',b=stakes(D,'sf'))
if job=='capture':  # short/long the perpetual against the index over [T-1 min, T+1 min], and unhedged, by |F|
    D=J(panel(part,['b-1','b0','x0'])); S=D[D.set&D.J.notna()].copy(); sg=np.sign(S.F); S['hedged']=(S.F-S.J)*sg; S['unhedged']=(S.F-S.J-trim(S.x0))*sg; a=S.F.abs()
    for lo,hi in((0,1.01),(1.01,2.5),(2.5,5),(5,10),(10,20),(20,40),(40,80),(80,201)):
        g=S[(a>lo)&(a<=hi)]
        for y in('hedged','unhedged'):
            u=g[y].dropna(); t=g.t[u.index]; c=(u-u.mean()).groupby(t).sum(); add(test=y,v=lo,sample=f'{lo}-{hi}',absF=a[u.index].mean(),b=(u.mean(),np.sqrt((c**2).sum())/len(u),len(u)))
R=pd.DataFrame(R)
if 'est' in R: R['t']=R.est/R.se
R.to_csv(f'{ROOT}/results/sec_{part}_{job}.csv',index=False); print(R.round(3).to_string())
