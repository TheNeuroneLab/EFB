"""Third-round tests R1-R9, R11 on the cached panel. usage: 42_round3.py {cycle|random|collapse|switch|invariance|time|contracts|signs|liquid}"""
import sys; from lib import *; job=sys.argv[1]
def cache(parts=('conf','disc'),floor=.5,zmax=None,zmin=None):
    O=[]
    for i,p in enumerate(parts):
        d=pd.DataFrame({c:np.load(f'{ROOT}/data/panel/r3_{p}_{c}.npy') for c in('t','sid','n','new','set','F','k','I','z','sg','J','mx','tot')})
        if zmax: d=d[(d.z.abs()<=zmax)&(d.z.abs()>(zmin or -1))]
        d['part']=p; d['sid']+=100000*(p=='disc'); O.append(d)
    D=pd.concat(O,ignore_index=True); D['w']=1/np.clip(D.sg,floor,None)**2 if floor else 1.; D['R']=D.z+D.I; return D
def save(R): R=pd.DataFrame(R); R['t']=R.est/R.se if 'se' in R else np.nan; R.to_csv(f'{ROOT}/results/round3_{job}.csv',index=False); print(R.round(3).to_string())
def big(D,y,lo=15,hi=195,x='F',extra=None):
    """settlement-minus-control slope on the payment made; optional second regressor S*zeta"""
    D=D[(D.z.abs()-5>lo)&(D.z.abs()-5<=hi)&D[y].notna()]; sg=np.sign(D.z.values); z=np.abs(D.z.values)-5.; e=(sg>0)*1.; u=1-e; s=D.set.values*1.; F=np.where(s>0,np.nan_to_num(D.F.values)*sg,0.); X=[e,u,e*z,u*z,e*s,u*s,F]+([s*z] if extra else [])
    X=np.c_[tuple(X)].astype(float); k=np.abs(X).sum(0)>0; b,V=ols_cl(X[:,k],D[y].values.astype(float)*sg,D.w.values.astype(float),D.t.values.astype(np.int64),D.sid.values); m=int(s.sum())
    return [(b[-2],V[-2,-2]**.5,m),(b[-1],V[-1,-1]**.5,m)] if extra else (b[-1],V[-1,-1]**.5,m)
def oneside(D,y,lo=15,hi=195):
    D=D[(D.z.abs()-5>lo)&(D.z.abs()-5<=hi)&D[y].notna()]; sg=np.sign(D.z.values); z=(np.abs(D.z.values)-5.); e=(sg>0)*1.; b,V=ols_cl(np.c_[e,1-e,D.k.values*z].astype(float),D[y].values.astype(float)*sg,D.w.values.astype(float),D.t.values.astype(np.int64),D.sid.values); return b[-1],V[-1,-1]**.5,len(D)
def phase(D):
    D=D.sort_values(['sid','t']); l=D.t.where(D.set); D['ph']=(D.t-l.groupby(D.sid).ffill()).values; return D[(D.ph>=0)&(D.ph<D.n)]
if job=='cycle':
    D=phase(cache(('conf',),zmax=200)); R=[]
    for n in(8,4):
        for h in range(n):
            g=D[(D.n==n)&(D.ph==h)]
            for y in('J','tot'): b=kink(edge_frame(g,y,10)); R.append(dict(n=n,phase=h,stat='kink '+y,est=b[0],se=b[1],N=b[2]))
            b=oneside(g,'tot'); R.append(dict(n=n,phase=h,stat='large tot',est=b[0],se=b[1],N=b[2]))
    save(R)
if job=='random':
    D=phase(cache(('conf',),floor=2.,zmax=200)); D=D[D.n.isin([4,8])]; rng=np.random.default_rng(20261224); R=[]; out={}
    cell=(D.sid.astype(np.int64)*20+D.n).values; uc,ci=np.unique(cell,return_inverse=True); D['ci']=ci; nn=uc%20
    def mats(D,kind):
        if kind=='kink':
            o=[]
            for e,sg in((5,1),(-5,-1)):
                z=(D.z.values-e)*sg; q=(z<10)&(z>-5)&D.J.notna().values; o.append((D[q],z[q],sg,D.J.values[q]*sg,(1-np.abs(z[q])/10)*D.w.values[q]))
            ed=np.concatenate([np.full(len(a[1]),a[2]>0) for a in o])*1.; z=np.concatenate([a[1] for a in o]); y=np.concatenate([a[3] for a in o]); w=np.concatenate([a[4] for a in o]); g=pd.concat([a[0][['ci','ph','k']] for a in o]); X=np.c_[np.ones(len(z)),z,ed,ed*z,g.k.values*np.maximum(z,0)]
        else:
            g=D[(D.z.abs()>20)&(D.z.abs()<=200)&D.tot.notna()]; sg=np.sign(g.z.values); z=np.abs(g.z.values)-5; ed=(sg>0)*1.; X=np.c_[ed,1-ed,g.k.values*z]; y=g.tot.values*sg; w=g.w.values
        X=X.astype(float); id=(g.ci.values*8+g.ph.values).astype(int); m=len(uc)*8; p=X.shape[1]; XX=np.stack([np.bincount(id,w*X[:,a]*X[:,b],m) for a in range(p) for b in range(p)],1); Xy=np.stack([np.bincount(id,w*X[:,a]*y,m) for a in range(p)],1); return XX,Xy,p
    for kind in('kink','large'):
        XX,Xy,p=mats(D,kind); f=lambda ph:np.linalg.solve(XX[np.arange(len(uc))*8+ph].sum(0).reshape(p,p),Xy[np.arange(len(uc))*8+ph].sum(0))[-1]
        a=f(np.zeros(len(uc),int)); d=np.array([f(rng.integers(1,nn)) for _ in range(5000)]); out[kind]=d; R.append(dict(stat=kind,est=a,se=d.std(),mean=d.mean(),lo=d.min(),hi=d.max(),p=(1+(np.abs(d)>=abs(a)).sum())/(len(d)+1),N=len(d)))
    np.savez(ROOT+'/results/round3_random_draws.npz',**out); save(R)
if job=='collapse':
    D=cache(zmax=400,zmin=5); D['g']=np.select([(D.n==8),(D.n==4)&~D.new,(D.n==4)&D.new,(D.n==1)],['8h','4h before','4h after','1h'],'x'); sg=np.sign(D.z); D['y']=D.tot*sg; D['d']=D.z.abs()-5; D['pay']=D.F*sg; D=D[D.y.notna()]; R=[]; O=[]
    for l,g in D.groupby('g'):                                   # remove control-hour reversion, by regime and side
        for s in(1,-1):
            q=(np.sign(g.z)==s); c=g[q&~g.set]
            if len(c)<200: continue
            X=np.c_[np.ones(len(c)),c.d]; W=np.sqrt(c.w.values)[:,None]; b=np.linalg.lstsq(X*W,c.y.values*W[:,0],rcond=None)[0]; i=g.index[q]; D.loc[i,'y']=(g.y[q]-b[0]-b[1]*g.d[q]).astype(np.float32)
    S=D[D.set&(D.pay>0)]
    def cm(h): m=np.average(h.y,weights=h.w); u=h.w.values*(h.y.values-m); return m,np.sqrt((np.bincount(np.unique(h.t,return_inverse=True)[1],u)**2).sum())/h.w.sum()
    for x,E in(('d',[2,5,10,20,35,60,100,170,300]),('pay',[1,2.5,5,10,20,35,60,100,200])):
        for a,b in zip(E[:-1],E[1:]):
            for l,h in S[(S[x]>a)&(S[x]<=b)].groupby('g'):
                if len(h)<40: continue
                m,e=cm(h); O.append(dict(x=x,g=l,lo=a,hi=b,xm=np.average(h[x],weights=h.w),pay=np.average(h.pay,weights=h.w),y=m,s=e,n=len(h)))
    O=pd.DataFrame(O); O.to_csv(ROOT+'/results/round3_collapse_bins.csv',index=False); print(O.round(2).to_string())
    from scipy.stats import chi2
    for x in('d','pay'):
        o=O[O.x==x].copy(); o['r']=o.y/o.xm; o['rs']=o.s/o.xm; Q=0; df=0            # response per unit of x, homogeneity across regimes within bins
        for _,h in o.groupby('lo'):
            if len(h)>1: w=1/h.rs**2; m=(w*h.r).sum()/w.sum(); Q+=(w*(h.r-m)**2).sum(); df+=len(h)-1
        R.append(dict(stat=f'heterogeneity across regimes given {"premium" if x=="d" else "payment"}',est=Q,se=np.nan,df=df,p=chi2.sf(Q,df),ratio=Q/df))
    save(R)
if job=='switch':
    D=cache(floor=2.,zmax=200); h=D.t%8; s=D[D.set]; a=s[(s.t%8==4)&(s.n==4)].groupby('sid').t.min(); b=s[s.n==8].groupby('sid').t.agg(['min','max']); R=[]
    # first settlement at 04, 12 or 20 UTC, preceded by at least 60 days with an eight-hour interval and none with four
    sw={k:v for k,v in a.items() if k in b.index and b['min'][k]<v-1440}; D['e']=D.t-D.sid.map(sw); G=D[D.e.notna()&(D.e.abs()<=4380)]; G=G[((G.e<0)&(G.n==8))|((G.e>=0)&(G.n==4))]; print('switchers',len(sw),G.sid.nunique())
    np.save(ROOT+'/results/round3_switchers.npy',np.array(sorted(sw)))
    for lab,H in(('04/12/20 UTC',G.t%8==4),('00/08/16 UTC',G.t%8==0)):
        for per,q in(('before',G.e<0),('after',G.e>=0)):
            g=G[H&q]
            for y in('J','tot'): k=kink(edge_frame(g,y,10)); R.append(dict(hours=lab,period=per,stat='kink '+y,est=k[0],se=k[1],N=k[2]))
            for y in('J','tot'): k=oneside(g,y); R.append(dict(hours=lab,period=per,stat='large '+y,est=k[0],se=k[1],N=k[2]))
        for m in range(-6,6):
            g=G[H&(G.e>=730*m)&(G.e<730*(m+1))]; k=oneside(g,'tot',5,195); R.append(dict(hours=lab,period=f'month {m}',stat='slope beyond 5 bp tot',est=k[0],se=k[1],N=k[2]))
    save(R)
if job=='invariance':
    D=cache(floor=2.,zmax=200,zmin=5); D=D[D.n.isin([4,8])&D.tot.notna()&D.set]; sg=np.sign(D.z.values); D['y']=D.tot*sg; D['pay']=D.F*sg; D['d']=D.z.abs()-5; D=D[D.pay>0]; tr=D[~D.new]; te=D[D.new&(D.n==4)]; R=[]
    K=np.array([0,2,5,10,20,40,80,195.]); B=lambda x:np.maximum(0,np.minimum(np.asarray(x)[:,None],K[1:])-K[:-1]).clip(0)          # piecewise linear through the origin
    P={}
    for x,l in(('pay','payment'),('d','premium')):
        for t,T in(('all',tr),('4h only',tr[tr.n==4])):
            W=np.sqrt(T.w.values)[:,None]; from scipy.optimize import nnls; b=nnls(np.nan_to_num(B(T[x].values)*W).astype(float),(T.y.values*W[:,0]).astype(float))[0]; f=B(te[x].values)@b; P[l,t]=f; q=(te.d>15).values
            for lab,m in(('all',np.ones(len(te),bool)),('large',q)):
                b2,V=ols_cl(f[m][:,None],te.y.values[m].astype(float),te.w.values[m].astype(float),te.t.values[m].astype(np.int64),te.sid.values[m]); w=te.w.values[m]; e=te.y.values[m]-f[m]; R.append(dict(stat=f'{l}, trained on {t}, {lab}',est=b2[0],se=V[0,0]**.5,r2=1-(w*e**2).sum()/(w*te.y.values[m]**2).sum(),N=int(m.sum())))
            if t=='all': np.save(f'{ROOT}/results/round3_inv_{l}.npy',np.c_[K[1:],np.cumsum(b*np.diff(K))])
    for t in('all','4h only'):
        for lab,m in(('all',np.ones(len(te),bool)),('large',(te.d>15).values)):
            w=te.w.values[m]; l1=(te.y.values-P['premium',t])[m]**2-(te.y.values-P['payment',t])[m]**2; b2,V=ols_cl(np.ones((m.sum(),1)),l1.astype(float),w.astype(float),te.t.values[m].astype(np.int64)); R.append(dict(stat=f'loss premium minus loss payment, {t}, {lab}',est=b2[0],se=V[0,0]**.5,N=int(m.sum())))
    O=[]
    E=[2,5,10,20,35,60,100,195]
    for a,b in zip(E[:-1],E[1:]):
        m=((te.d>a)&(te.d<=b)).values; h=te[m]; w=h.w.values; mu=np.average(h.y,weights=w); u=w*(h.y.values-mu); O.append(dict(lo=a,hi=b,d=np.average(h.d,weights=w),y=mu,s=np.sqrt((np.bincount(np.unique(h.t,return_inverse=True)[1],u)**2).sum())/w.sum(),pay=np.average(P['payment','all'][m],weights=w),prem=np.average(P['premium','all'][m],weights=w),n=int(m.sum())))
    pd.DataFrame(O).to_csv(ROOT+'/results/round3_inv_bins.csv',index=False); print(pd.DataFrame(O).round(2).to_string()); save(R)
if job=='time':
    D=cache(zmax=400,zmin=20); dt=dstr(D.t); D['q']=dt.dt.year*4+dt.dt.quarter-1; D['yr']=dt.dt.year; R=[]
    for q,g in D.groupby('q'):
        if g.set.sum()<150: continue
        for y in('J','tot'): b=big(g,y); R.append(dict(per=f'{q//4}Q{q%4+1}',stat='payment '+y,est=b[0],se=b[1],N=b[2]))
    for l,g in(('before 18 Sep 2025',D[~D.new]),('after',D[D.new])):
        a,b=big(g,'tot',15,395,extra=True); R+= [dict(per=l,stat='joint payment',est=a[0],se=a[1],N=a[2]),dict(per=l,stat='joint premium',est=b[0],se=b[1],N=b[2])]
    for yr,g in D.groupby('yr'): a,b=big(g,'tot',15,395,extra=True); R+=[dict(per=str(yr),stat='joint payment',est=a[0],se=a[1],N=a[2]),dict(per=str(yr),stat='joint premium',est=b[0],se=b[1],N=b[2])]
    save(R)
if job=='contracts':
    D=cache(zmax=200,zmin=20); D=D[D.tot.notna()]; c=D[D.set].groupby('sid').size(); R=[]
    for s in c.index[c>=40]:
        g=D[D.sid==s]; sg=np.sign(g.z.values); z=np.abs(g.z.values)-5.; S=g.set.values*1.; F=np.where(S>0,np.nan_to_num(g.F.values)*sg,0.); X=np.c_[np.ones(len(g)),z,S,F]; b,V=ols_cl(X.astype(float),g.tot.values.astype(float)*sg,np.ones(len(g)),(g.t.values//24).astype(np.int64)); R.append(dict(sid=s,part=g.part.iloc[0],est=b[3],se=V[3,3]**.5,N=int(S.sum())))
    R=pd.DataFrame(R); w=1/R.se**2; mu=(w*R.est).sum()/w.sum(); Q=(w*(R.est-mu)**2).sum(); k=len(R); t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())); ws=1/(R.se**2+t2); m=(ws*R.est).sum()/ws.sum(); R['eb']=(R.est/R.se**2+m/t2)/(1/R.se**2+1/t2) if t2>0 else m
    print('contracts',k,'random-effects mean',m,ws.sum()**-.5,'between sd',t2**.5,'raw>0',(R.est>0).mean(),'t>1.96',(R.est/R.se>1.96).mean(),'t<-1.96',(R.est/R.se<-1.96).mean(),'median',R.est.median(),'eb range',R.eb.quantile([.05,.95]).values,'I2',max(0,1-(k-1)/Q))
    json.dump(dict(k=k,mean=m,se=ws.sum()**-.5,sd=t2**.5,pos=(R.est>0).mean(),sig=(R.est/R.se>1.96).mean(),neg=(R.est/R.se<-1.96).mean(),median=R.est.median(),eb05=R.eb.quantile(.05),eb95=R.eb.quantile(.95)),open(ROOT+'/results/round3_contracts.json','w')); R.to_csv(ROOT+'/results/round3_contracts.csv',index=False)
if job=='signs':
    D=cache(('conf',)); R=[]; pay=(D.k*(D.I+np.sign(D.z)*np.clip(D.z.abs()-5,0,None))).where(~D.set,D.F)
    for y in('J','tot'):
        q=(D[y].notna()&(D[y]!=0)&(pay.abs()>0.01)).values; ok=(np.sign(D[y].values[q])==np.sign(pay.values[q]))*1.; p=np.abs(pay.values[q]); s=D.set.values[q]; t=D.t.values[q]; E=[0,1.01,2.5,5,10,20,40,80,250]
        for a,b in zip(E[:-1],E[1:]):
            for lab,S in(('settlement',s),('control',~s)):
                m=S&(p>a)&(p<=b); x=ok[m]; mu=x.mean(); u=x-mu; R.append(dict(y=y,sample=lab,lo=a,hi=b,pay=p[m].mean(),est=mu,se=np.sqrt((np.bincount(np.unique(t[m],return_inverse=True)[1],u)**2).sum())/len(x),N=int(m.sum())))
    save(R)
if job=='liquid':
    D=cache(floor=2.); v=np.concatenate([np.load(f'{ROOT}/data/panel/r3_{p}_vbase.npy') for p in('conf','disc')]); D['v']=v; R=[]; L=D[(D.z.abs()>20)&(D.z.abs()<=200)].copy(); qs=np.quantile(L.v[L.set],[.2,.4,.6,.8]); L['q']=np.digitize(L.v,qs); D['q']=np.digitize(D.v,qs)
    for q in range(5):
        for y in('J','mx','tot'): b=big(L[L.q==q],y); R.append(dict(q=q+1,stat='large '+y,est=b[0],se=b[1],N=b[2]))
        g=D[(D.q==q)&(D.z.abs()<=20)]
        for y in('J','tot'): b=dkink(edge_frame(g[g.set],y,10),edge_frame(g[~g.set],y,10)); R.append(dict(q=q+1,stat='edge '+y,est=b[0],se=b[1],N=b[2]))
    print('cutoffs',qs); save(R)
