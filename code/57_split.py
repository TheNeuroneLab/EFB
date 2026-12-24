"""G6. Response of the index (spot) and of the price after the payment by sign, volume, perpetual-to-spot volume, borrowable and coin. usage: 57_split.py index | trades"""
import sys; from r4lib import *; job=sys.argv[1]; NM={int(k):v for k,v in json.load(open(C4+'names.json')).items()}; import re
base_=lambda s:re.sub(r'^(1000000|10000|1000|1M)(?=[A-Z])','',s)
info=pd.DataFrame(json.load(open(ROOT+'/data/book/spot_info.json'))).set_index('symbol'); bor={s for s in info.index if info.isMarginTradingAllowed[s]}; listed=set(info.index[info.status=='TRADING'])
STB={'PAXGUSDT','USDCUSDT','XAUTUSDT','BTCDOMUSDT'}
if job=='index':
    o=Out('g6_index'); D=load4(['b-1','b0','mall0','mun0','vbase'],floor=2.); D['s']=D.sid.map(NM); D=D[~D.s.isin(STB)]; D['J']=trim(D.b0-D['b-1']); D['sp']=D.s.map(base_); D['cls']=np.where(D.sp.isin(bor),'borrowable now',np.where(D.sp.isin(listed),'spot listed, not borrowable','no Binance spot'))
    D['tot']=D.J+D.mun0; C=D[D.part=='conf']; r=C.vbase.groupby(C.t).rank(pct=True); D['q']=np.ceil(r*5); C=D[D.part=='conf']
    def row(g,**k):
        for sn,s in(('both',0),('positive',1),('negative',-1)):
            h=g if s==0 else g[np.sign(g.z)==s]
            for y in('mun0','tot'):
                b=big(h,y)
                if b[2]>150: o.add(b,sign=sn,y={'mun0':'spot index','tot':'total'}[y],**k)
    for nm,g in(('all, confirmation',C),('all, discovery',D[D.part=='disc'])): row(g,split=nm)
    for q in range(1,6): row(C[C.q==q],split=f'volume quintile {q}')
    for c in('borrowable now','spot listed, not borrowable','no Binance spot'): row(C[C.cls==c],split=c); row(C[(C.cls==c)&(C.q>=4)],split=c+', top two volume quintiles')
    for s in('BTCUSDT','ETHUSDT'):
        g=D[D.s==s].copy(); g['J']=g.J; S=g[g.set]; print(s,'payments above 5bp',(S.F.abs()>5).sum(),'above 2bp',(S.F.abs()>2).sum(),'max',S.F.abs().max())
        for y,c in(('J','J'),('raw index','rawx')):
            if c=='rawx': g['rawx']=np.load(C4+'raw0.npy')[g.index]
            for lab,h in(('settlement hours',g[g.set]),('control hours',g[~g.set])):
                h=h[(h.F.abs()>1.05) if lab[0]=='s' else (h.z.abs()>5)]; h=h[h[c].notna()]; x=(h.F if lab[0]=='s' else np.sign(h.z)*(h.z.abs()-5+1)).values.astype(float)
                if len(h)<20: continue
                b,V=ols_cl(np.c_[np.ones(len(h)),x],h[c].values.astype(float),np.ones(len(h)),h.t.values.astype(np.int64)//24); o.add((b[1],V[1,1]**.5,len(h)),split=s,sign=lab,y=y)
    o.save()
else:
    o=Out('g6_trades'); O=ROOT+'/data/spot_large'; E=pd.read_csv(O+'/events.csv'); W=np.load(O+'/win.npz')['W']; inv={v:k for k,v in NM.items()}
    D=load4(['b-1','b0','mun0','market0','vbase'],floor=2.); E['rid']=np.arange(len(E)); D=D[D.part=='conf']; D=D.merge(E[['sid','t','rid','s','sp']],on=['sid','t'],how='inner'); D=D.drop_duplicates('rid'); W=W[D.rid.values]
    T=570; lp=np.log(W[:,:,0]); H=D.t.values
    # control hours: the hours of the same window in which the contract did not pay (T-4h and T-2h for eight-hour, T-2h for four-hour contracts), premium not available there, so the change itself is used as the noise benchmark
    D['r0']=(lp[:,T]-lp[:,T-1])*1e4; D['r1']=(lp[:,T+1]-lp[:,T-1])*1e4; D['rc']=(lp[:,T-120]-lp[:,T-121])*1e4; D['vs']=np.nanmean(W[:,T-60:T-10,1],1); D['ratio']=D.vbase/D.vs.clip(lower=1); D['J']=trim(D.b0-D['b-1']); D['spot']=trim(D.r0,500)-D.market0; D['idx']=D.mun0; D['tot']=D.J+D.spot; D['borrow']=D.sp.isin(bor); D['hedged']=0.
    print(len(D),'share negative',(D.z<0).mean(),'borrowable',D.borrow.mean(),'median perp/spot volume',D.ratio.median(),'corr spot, index',D[['spot','idx']].corr().iloc[0,1].round(3))
    def lin(g,y):
        g=g[g[y].notna()&(g.F.abs()>.5)]; s=np.sign(g.F.values); u=(s>0)*1.; X=np.c_[u,1-u,g.F.abs()].astype(float); X=X[:,np.abs(X).sum(0)>0]; b,V=ols_cl(X,g[y].values.astype(float)*s,g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); return b[-1],V[-1,-1]**.5,len(g)
    rq=np.ceil(D.ratio.rank(pct=True)*3); vq=np.ceil(D.vs.rank(pct=True)*3)
    for nm,q in [('all',D.t>0),('perp/spot volume low',rq==1),('perp/spot volume middle',rq==2),('perp/spot volume high',rq==3),('spot volume low',vq==1),('spot volume middle',vq==2),('spot volume high',vq==3),('borrowable now',D.borrow),('not borrowable',~D.borrow)]:
        for sn,s in(('both',D.t>0),('positive',D.F>0),('negative',D.F<0)):
            g=D[q&s]
            for y in('spot','idx','tot'):
                if len(g)>100: o.add(lin(g,y),split=nm,sign=sn,y=y)
    o.save()
