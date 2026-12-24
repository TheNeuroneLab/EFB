"""G6, last question. Gain of a hedged receiver before and after the cost of the round trip in both markets, by payment size, sign and whether the coin can be borrowed."""
from r4lib import *; import re
NM={int(k):v for k,v in json.load(open(C4+'names.json')).items()}; b_=lambda s:re.sub(r'^(1000000|10000|1000|1M)(?=[A-Z])','',s); I=pd.DataFrame(json.load(open(ROOT+'/data/book/spot_info.json'))).set_index('symbol'); B=pd.concat([pd.read_csv(f) for f in glob.glob(ROOT+'/data/book/snap_*.csv')]); hp=B[B.kind=='perp'].groupby('s').spread.median()/2; hs=B[B.kind=='spot'].groupby('s').spread.median()/2; dp=B[B.kind=='perp_depth'].groupby('s').c10k.median()
D=load4(['b-1','b0','v0','vbase']); D=D[D.set&(D.part=='conf')&(D.F.abs()>5)&(D.F.abs()<=400)].copy(); D['J']=trim(D.b0-D['b-1'],500); D=D[D.J.notna()]; D['s']=D.sid.map(NM); D['sp']=D.s.map(b_); D['p']=D.F.abs(); D['h']=D.p-D.J*np.sign(D.F); D['cls']=np.where(~D.sp.isin(I.index),'no spot on Binance',np.where(D.sp.map(I.isMarginTradingAllowed).fillna(False).astype(bool),'margin pair','spot, no margin')); D['bin']=pd.cut(D.p,[5,10,25,70,200,400]); D['hsp']=D.sp.map(hs); D['hpp']=D.s.map(hp)
o=Out('g6_hedged')
def m(g,v): b,V=ols_cl(np.ones((len(g),1)),g[v].values.astype(float),np.ones(len(g)),g.t.values.astype(np.int64),g.sid.values); return b[0],V[0,0]**.5,len(g)
for (bn,sg,c),g in D.groupby(['bin',np.sign(D.F),'cls'],observed=True):
    if len(g)<60: continue
    # taker fees 5 bp per perpetual trade and 10 bp per spot trade, half-spread on each of the four trades
    k=g[g.hsp.notna()&g.hpp.notna()]; c_=30+2*(k.hsp+k.hpp); o.add(m(g,'h'),pay=str(bn),sign='+' if sg>0 else '-',cls=c,mean_pay=g.p.mean(),median_gain=g.h.median(),cost=c_.mean() if len(k)>30 else np.nan,net=(k.h-c_).mean() if len(k)>30 else np.nan,share_positive_net=((k.h-c_)>0).mean() if len(k)>30 else np.nan,vol_min_kusd=g.vbase.median()/1e3)
o.save()
