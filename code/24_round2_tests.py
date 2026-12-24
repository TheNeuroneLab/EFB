"""S1 and S2 tests. usage: 24_round2_tests.py bybit | spot"""
import sys; from lib import *; job=sys.argv[1]; R=[]
def add(t,b): R.append(dict(test=t,est=float(b[0]),se=float(b[1]),t=float(b[0]/b[1]),n=int(b[2])))
def lin(d,y,lo=15,hi=195,base=True):
    """d: rows with zz (signed distance beyond edge), s (settlement), F (actual payment), w, t, sid. Side-specific intercept, slope and settlement shift; slope on payment."""
    sg=np.sign(d.zz.values); z=np.abs(d.zz.values); q=(z>lo)&(z<=hi)&np.isfinite(d[y].values.astype(float)); d=d[q]; sg=sg[q]; z=z[q]; e=(sg>0)*1.; u=1-e; s=d.s.values.astype(float)
    X=np.c_[e,u,e*z,u*z,e*s,u*s,np.where(s>0,d.F.values*sg,0)] if base else np.c_[e,u,np.where(s>0,d.F.values*sg,0)]
    X=X[:,np.abs(X).sum(0)>0].astype(float); b,V=ols_cl(X,d[y].values.astype(float)*sg,d.w.values.astype(float),d.t.values.astype(np.int64),d.sid.values.astype(int)); return b[-1],V[-1,-1]**.5,int(s.sum())
if job=='bybit':
    A0h,A1h=1727740800//3600,1759276800//3600
    O=ROOT+'/data/bybit_large'; E=pd.read_csv(O+'/events.csv'); FF=pd.read_csv(O+'/funding.csv.gz'); fmap={(s,t):f for s,t,f in zip(FF.s,FF['T'],FF.F)}
    rows=[]
    # market index move from the 60-contract panel, precision weighted
    M=panel('bybit',['x0']); M['x']=trim(M.x0,500); M=M[M.x.notna()]; mk=((M.x*M.w).groupby(M.t).sum()/M.w.groupby(M.t).sum()).to_dict()
    sid={s:i for i,s in enumerate(sorted(E.s.unique()))}
    for f in sorted(glob.glob(O+'/win_*.npz')):
        z=np.load(f); W=z['W']
        for i,w in zip(z['ix'],W):
            r=E.loc[i]; T=int(r['T']); n=int(r.n); a=T//3600000*60-930; p,b,x=w[:,0],w[:,1],w[:,2]; L=60*n; wt=np.arange(1,L+1)/(L*(L+1)/2)
            sg=np.nanmean(np.abs(np.diff(b[330:870])))                         # noise over the nine hours that end one hour before T
            for h in range(-15,2):
                m=930+60*h
                if m-L<0 or m+10>1000: continue
                t=T//3600000+h; F=fmap.get((r.s,t*3600000)); q=p[m-L:m]
                if np.isfinite(q).mean()<1: continue
                rows.append((t,sid[r.s],h,n,F if F is not None else np.nan,q@wt,F is not None,b[m]-b[m-1],x[m]-x[m-1],b[m+4]-b[m-1],x[m+4]-x[m-1],b[m-1]-b[m-6],sg))
    D=pd.DataFrame(rows,columns='t sid h n F R s J x0 J5 x5 pre sg'.split()).sort_values('h',key=abs).drop_duplicates(['t','sid']); I=D.n/8
    D['zz']=D.R-I; D['zz']-=np.sign(D.zz)*5; D.loc[(D.R-I).abs()<=5,'zz']=0; D['w']=1/np.clip(D.sg,.5,None)**2
    ff=D.R+np.clip(I-D.R,-5,5); S=D[D.s]; print('formula within 0.5bp:',round(((S.F-ff[D.s]).abs()<.5).mean(),3),'| within 0.5bp or capped:',round((((S.F-ff[D.s]).abs()<.5)|(S.F.abs()<ff[D.s].abs())).mean(),3)); 
    D=D[~D.s|((D.F-ff).abs()<.5)|(D.F.abs()<ff.abs())]
    D['mx']=trim(D.x0-D.t.map(mk),500); D['J']=trim(D.J); D['tot']=D.J+D.mx; D['mxraw']=trim(D.x0,500); D['totraw']=D.J+D.mxraw
    g=D[(D.zz.abs()>15)&(D.zz.abs()<=195)&D.w.notna()]; print('settlements',int(g.s.sum()),'control hours',int((~g.s).sum()),'contracts',g.sid.nunique(),'positive share',round((g[g.s].zz>0).mean(),3))
    for y in('J','mx','tot','mxraw','totraw','pre'): add('Bybit '+y,lin(D,y))
    N=D[D.zz<0]; P=D[D.zz>0]
    for y in('J','mx','tot'): add('Bybit negative '+y,lin(N,y)); add('Bybit positive '+y,lin(P,y))
    D2=D.copy(); D2['w']=1.
    for y in('J','mx','tot'): add('Bybit unweighted '+y,lin(D2,y))
    B=set(json.load(open(ROOT+'/data/bybit/universe.json'))); nm={i:s for s,i in sid.items()}; q=D.sid.map(nm).isin(B)
    for y in('J','mx','tot'): add('Bybit outside the 60-contract sample '+y,lin(D[~q],y))
    # overlap with Binance: same coin, same hour. Large Bybit settlements split by what the Binance contract paid at that second
    base=lambda x:re.sub(r'(USDT|USDC)$','',re.sub(r'(1000000|10000|1000|1M)(?=(USDT|USDC)$)','',re.sub(r'^(1000000|10000|1000|1M)(?=[A-Z])','',x)))
    want={base(v) for v in nm.values()}; bn=[]                             # every contract in the archive on the same coin, before any sample filter
    for y in symbols('all'):
        if base(y) not in want: continue
        a=np.load(f'{ROOT}/data/hourly/{y}.npy',mmap_mode='r'); tt=np.asarray(a[:,CI['t']]).astype(int); k=(tt>=A0h)&(tt<A1h); f=np.asarray(a[:,CI['F']])[k]; g=~np.isnan(f); bn.append(pd.DataFrame(dict(sym=base(y),t=tt[k][g],Fb=np.abs(f[g]))))
    bn=pd.concat(bn).groupby(['sym','t']).Fb.max().reset_index(); D['sym']=D.sid.map(nm).map(base); D=D.merge(bn,on=['sym','t'],how='left')
    print('raw Binance payments matched',len(bn)); alone=D.Fb.isna()|(D.Fb<2); both=~alone
    for y in('J','mx','tot'): add('Bybit, no Binance payment at that second (none, or below 2 bp) '+y,lin(D[~D.s|alone],y)); add('Bybit, Binance pays at the same second '+y,lin(D[~D.s|both],y))
if job=='spot':
    O=ROOT+'/data/spot_large'; E=pd.read_csv(O+'/events.csv'); W=np.load(O+'/win.npz')['W']; D=panel('conf',['b-1','b0','x0','x-6','x-3']); D['mkt']=trim(D.x0,500)-mktadj(D,'x0'); D['mx']=mktadj(D,'x0'); D['J']=trim(D.b0-D['b-1'])
    D=D[D.z.abs()>20]; K=D.set_index(['sid','t']); rows=[]; paths=[]
    ix={k:i for i,k in enumerate(K.index)}; V=K[['z','F','set','w','mkt','mx','J']].astype(float).values
    for r,w in zip(E.itertuples(),W):
        c=np.log(w[:,0])*1e4; v=w[:,1]; im=2*w[:,2]-v
        for h in range(-8,8):
            m=570+60*h; i=ix.get((r.sid,int(r.t)+h))
            if i is None or m-61<0 or m+10>1000: continue
            q=V[i]; base=np.nanmean(v[m-61:m-1])
            rows.append((r.sid,int(r.t)+h,h,*q,c[m]-c[m-1],c[m+4]-c[m-1],c[m-1]-c[m-6],(im[m-5:m].sum())/max(v[m-5:m].sum(),1e-9) if v[m-5:m].sum()>0 else np.nan,im[m]/v[m] if v[m]>0 else np.nan,im[m:m+5].sum()/v[m:m+5].sum() if v[m:m+5].sum()>0 else np.nan,np.log((v[m]+1)/(base+1))))
            if h==0: paths.append(np.r_[np.sign(q[0]),abs(q[1]),q[3],c[m-60:m+61]-c[m-1],(im[m-60:m+61]/np.where(v[m-60:m+61]>0,v[m-60:m+61],np.nan))])
    D=pd.DataFrame(rows,columns='sid t h z F s w mkt mx J r0 r5 pre ib1 i0 i5 lv'.split()).sort_values('h',key=abs).drop_duplicates(['sid','t']); D['s']=D.s>0; D['zz']=D.z-np.sign(D.z)*5
    D['spot']=trim(D.r0,500)-D.mkt; D['spot5']=trim(D.r5,800); D['spotraw']=trim(D.r0,500); D['tot']=D.spot+D.J; D['pre']=trim(D.pre,500)
    g=D[(D.zz.abs()>15)&(D.zz.abs()<=195)]; print('settlements',int(g.s.sum()),'control hours',int((~g.s).sum()),'contracts',g.sid.nunique())
    for y in('spot','spotraw','spot5','pre','mx','J','tot'): add('Spot trades '+y,lin(D,y))
    for c in('ib1','i0','i5','lv'): D[c+'s']=D[c]*np.sign(D.zz) if c!='lv' else D[c]
    q=D[D.zz.abs()>15]                        # level shifts, settlement minus control, signed so that + is in the direction of the payment
    for c,l in(('ib1s','spot taker imbalance, 5 min before T'),('i0s','spot taker imbalance, first minute'),('i5s','spot taker imbalance, first 5 min'),('lvs','spot log volume, first minute')):
        d=q[q[c].notna()]; b,Vv=ols_cl(np.c_[np.ones(len(d)),d.s*1.].astype(float),d[c].values.astype(float),np.ones(len(d)),d.t.values.astype(np.int64),d.sid.values.astype(int)); add(l+', settlement minus control',(b[1],Vv[1,1]**.5,int(d.s.sum()))); add(l+', control mean',(b[0],Vv[0,0]**.5,int((~d.s).sum())))
    P=np.array(paths); np.savez_compressed(ROOT+'/results/round2_spot_path.npz',P=P.astype('f4'))
R=pd.DataFrame(R); R.to_csv(f'{ROOT}/results/round2_{job}.csv',index=False); print(R.round(3).to_string())
