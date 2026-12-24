"""Matched controls for the 56 contracts that moved from eight to four hours, in the specification of fig:switch (per unit of formula payment, premiums 15 to 195 bp beyond the edge, both samples)."""
exec(open(__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/42_round3.py').read().split("if job=='cycle'")[0].replace("job=sys.argv[1]","job='switch'"))
from r4lib import Out
D=cache(floor=2.,zmax=200); D=D[D.n.isin([1,4,8])].copy(); D['h']=(D.t%8).astype(int); st=D[D.set]
b=st[st.n==8].groupby('sid').t.agg(['min','max']); a=st[(st.h==4)&(st.n==4)].groupby('sid').t.min(); sw={k:v for k,v in a.items() if k in b.index and b['min'][k]<v-1440}; ref=set(np.load(ROOT+'/results/round3_switchers.npy').tolist()); print('switchers',len(sw),'same set as before',set(sw)==ref)
def slope(g,lo=15,hi=195):
    z=g.z.abs()-5; g=g[(z>lo)&(z<=hi)&g.tot.notna()]; s=np.sign(g.z.values); z=np.abs(g.z.values)-5.; e=(s>0)*1.; V_=ols_cl(np.c_[e,1-e,g.k.values*z].astype(float),g.tot.values.astype(float)*s,g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); return V_[0][-1],V_[1][-1,-1]**.5,len(g)
o=Out('switch_matched'); e=D.t-D.sid.map(sw); T=D[e.notna()&(e.abs()<=4380)].assign(e=e); T=T[((T.e<0)&(T.n==8))|((T.e>=0)&(T.n==4))]
for l,h in(('new hours',4),('old hours',0)):
    for per,q in(('before',T.e<0),('after',T.e>=0)): o.add(slope(T[(T.h==h)&q]),group='switchers',hours=l,period=per)
vq=pd.DataFrame(dict(sid=np.load(ROOT+'/data/panel/r4/sid.npy'),v=np.load(ROOT+'/data/panel/r4/vbase.npy'))).groupby('sid').v.median(); vq=np.log(vq.clip(lower=1)); C=D[(D.n==8)&~D.sid.isin(sw)&(D.z.abs()>10)&D.h.isin([0,4])]; gs=dict(tuple(C.groupby('sid'))); acc={}
for k,v in sw.items():
    n=0
    for c in (vq[list(gs)]-vq[k]).abs().sort_values().index:
        x=gs[c]; x=x[(x.t>=v-4380)&(x.t<v+4380)]
        if (x.t<v).sum()<1 or (x.t>=v).sum()<1: continue
        for l,h in(('new hours',4),('old hours',0)):
            y=x[x.h==h]; acc.setdefault((l,'before'),[]).append(y[y.t<v]); acc.setdefault((l,'after'),[]).append(y[y.t>=v])
        n+=1
        if n==10: break
for (l,per),g in acc.items(): g=pd.concat(g).drop_duplicates(['sid','t']); o.add(slope(g),group='matched, eight hours throughout',hours=l,period=per,contracts=g.sid.nunique())
o.save()
