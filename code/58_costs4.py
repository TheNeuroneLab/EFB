"""G3 and G4. Unpriced amount against quoted trading costs by contract, and USDC against USDT contracts of the same coin. usage: 58_costs4.py costs | fee"""
import sys; from r4lib import *; job=sys.argv[1]; NM={int(k):v for k,v in json.load(open(C4+'names.json')).items()}
hrs=lambda s:pd.Timestamp(s).value/3.6e12
def netted(D,y):
    d=np.clip(D.z.abs().values-5,0,None); S=D.set.values; sg=np.sign(np.where(S,np.nan_to_num(D.F.values),D.z.values)); v=D[y].values.astype(float)*sg
    for s in(1,-1):
        a=(np.sign(D.z.values)==s)&(d>0); c=a&~S&np.isfinite(v); X=np.c_[np.ones(c.sum()),d[c]]; W=np.sqrt(D.w.values[c].astype(float))[:,None]; b=np.linalg.lstsq(X*W,v[c]*W[:,0],rcond=None)[0]; i=a&S; v[i]-=b[0]+b[1]*d[i]
    return v
D=load4(['b-1','b0','mall0','mun0','vbase']); D['J']=trim(D.b0-D['b-1']); D['tot']=D.J+D.mall0; D['totu']=D.J+D.mun0; D['s']=D.sid.map(NM)
if job=='costs':
    o=Out('g3'); B=pd.concat([pd.read_csv(f) for f in glob.glob(ROOT+'/data/book/snap_*.csv')]); q=B[B.kind=='perp'].groupby('s').spread.median(); dp=B[B.kind=='perp_depth'].groupby('s')[['c10k','c50k']].median(); sp=B[B.kind=='spot'].groupby('s').spread.median(); print('snapshots',B.time.nunique(),'spread quartiles perp',q.quantile([.1,.25,.5,.75,.9]).round(2).tolist(),'spot',sp.quantile([.25,.5,.75]).round(2).tolist(),'cost 10k',dp.c10k.quantile([.25,.5,.75]).round(2).tolist(),'50k',dp.c50k.quantile([.25,.5,.75]).round(2).tolist())
    for per,t0 in(('since July 2026',hrs('2026-07-01')),('since September 2025',T_NEW)):
        G=D[(D.t>=t0)&(D.part=='conf')].copy()
        for y in('tot','totu'):
            G['v']=netted(G,y); S=G[G.set&(G.F.abs()>10)&(G.F.abs()<=200)&G.v.notna()].copy(); S['u']=S.F.abs()-S.v; S['h']=S.s.map(q)/2; S['c']=S.s.map(dp.c10k); S=S[S.h.notna()&S.c.notna()]; t,h=S.t.values.astype(np.int64),S.sid.values; w=S.w.values.astype(float); vb=np.log(S.vbase.values.astype(float)+1); vb-=vb.mean(); p=S.F.abs().values-30.
            for nm,X in(('half-spread, bp',S.h.values),('cost of 10,000 dollars, bp',S.c.values)):
                x=np.clip(X.astype(float),None,np.quantile(X,.99))
                b,V=ols_cl(np.c_[np.ones(len(S)),x],S.u.values.astype(float),w,t,h); o.add((b[1],V[1,1]**.5,len(S)),period=per,bench=y,x=nm,spec='alone')
                b,V=ols_cl(np.c_[np.ones(len(S)),p,vb,x],S.u.values.astype(float),w,t,h); o.add((b[-1],V[-1,-1]**.5,len(S)),period=per,bench=y,x=nm,spec='payment and volume held fixed')
            k=np.ceil(S.c.rank(pct=True)*4)
            for j in(1,2,3,4):
                g=S[k==j]; b,V=ols_cl(np.ones((len(g),1)),g.u.values.astype(float),g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); o.add((b[0],V[0,0]**.5,len(g)),period=per,bench=y,x=f'mean u, impact {g.c.median():.1f} half-spread {g.h.median():.1f} pay {np.average(g.F.abs(),weights=g.w):.0f} contracts {g.s.nunique()}',spec=f'quartile {j}')
    o.save()
else:
    o=Out('g4'); inv={v:k for k,v in NM.items()}; C=[k for k,v in NM.items() if v.endswith('USDC')]; pr={k:inv.get(NM[k][:-1]+'T') for k in C}; A=D[D.sid.isin(C)].copy(); A['pid']=A.sid.map(pr); U=D[D.sid.isin(set(pr.values()))]
    for y in('tot','totu','J'):
        a=A.copy(); a['v']=netted(a,y); b_=U.copy(); b_['v']=netted(b_,y); a=a[a.set]; b_=b_[b_.set]; M=a.merge(b_[['sid','t','F','v','w','z']].rename(columns={'sid':'pid','F':'F2','v':'v2','w':'w2','z':'z2'}),on=['pid','t']); M=M[M.v.notna()&M.v2.notna()]
        for lab,lo,hi in(('no fee cut, Jan to 2 Apr 2024',hrs('2024-01-01'),hrs('2024-04-03 12:30')),('low fee, 3 Apr to Jul 2024',hrs('2024-04-03 12:30'),hrs('2024-08-01')),('fee not documented, Aug 2024 to Mar 2025',hrs('2024-08-01'),hrs('2025-03-12')),('4 bp taker, Mar 2025 on',hrs('2025-03-12'),1e9)):
            for pl,ph in((1.05,5),(2,15),(5,200)):
                g=M[(M.t>=lo)&(M.t<hi)&(np.sign(M.F)==np.sign(M.F2))&(M.F.abs()>pl)&(M.F.abs()<=ph)&(M.F2.abs()>pl)&(M.F2.abs()<=ph)]
                if len(g)<25: print('too few',y,lab,pl,ph,len(g)); continue
                w=1/(1/g.w+1/g.w2); d=(g.F.abs()-g.v)-(g.F2.abs()-g.v2)
                f=lambda x:(lambda r:(r[0][0],r[1][0,0]**.5,len(g)))(ols_cl(np.ones((len(g),1)),x.values.astype(float),w.values.astype(float),g.t.values.astype(np.int64),g.sid.values)); o.add(f(d),y=y,period=lab,pay=f'{pl}-{ph}',stat='u USDC minus u USDT',mean_pay=np.average(g.F.abs(),weights=w),u_usdc=np.average(g.F.abs()-g.v,weights=w),u_usdt=np.average(g.F2.abs()-g.v2,weights=w))
    o.save()
