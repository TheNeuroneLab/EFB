import sys; from lib import *
part,job=sys.argv[1:3]
D,S=prep(part,['b-6','b-3','b-2','b-11','b0','b4','b59','b29']+([f'v{m}' for m in VM]+[f'tb{m}' for m in VM]+['tbase'] if job=='flow' else [])+(['x0','x4'] if job=='mod' else []))
D=finalize(D); D['J']=(D.b0-D['b-1']).where(lambda x:x.abs()<300); D['hr']=(D.t%24).astype(int)
D['J5']=(D.b4-D['b-1']).where(lambda x:x.abs()<300)
def pr(l,b): print(f'{l:42s} {b[0]:+.3f} ({b[1]:.3f}) t={b[0]/b[1]:+5.1f} n={b[2]}',flush=True)
if job=='shape':
    D['z']=D.R-D.I; bins=[-200,-100,-60,-40,-30,-20,-15,-12,-10,-8,-7,-6,-5,-4,-3,-2,-1,0,1,2,3,4,5,6,7,8,10,12,15,20,30,40,60,100,200]
    D['bin']=pd.cut(D.z,bins); wm=lambda g,c:np.average(g[c],weights=g.w)
    G=D[D.J.notna()].groupby(['bin','set'],observed=True).apply(lambda g:pd.Series(dict(J=wm(g,'J'),z=wm(g,'z'),f=np.average(((g.R+np.clip(g.I-g.R,-5,5))*g.k-g.I*np.where(g.new,g.k,1)),weights=g.w),N=len(g),se=np.sqrt((g.w**2*(g.J-wm(g,'J'))**2).sum())/g.w.sum()))).unstack()
    print(G.round(2).to_string())
if job=='stakes':
    # settlement-minus-placebo local slopes of J on the running variable, by distance beyond the edge
    for lo,hi in((0,3),(3,7),(7,15),(15,30),(30,60),(60,120),(120,195)):
        o=[]
        for sg in(1,-1):
            z=(D.R-D.I)*sg-5; q=(z>lo)&(z<=hi)&D.J.notna(); g=D[q]; o.append(pd.DataFrame(dict(z=z[q],y=g.J*sg,s=g.set.astype(float),k=g.k,w=g.w,t=g.t,sid=g.sid,e=float(sg>0))))
        g=pd.concat(o); X=np.c_[np.ones(len(g)),g.z,g.s,g.e,g.e*g.s,g.z*g.s*g.k]
        b,V=ols_cl(X.astype(float),g.y.values.astype(float),g.w.values.astype(float),g.t.values,g.sid.values); pr(f'beyond edge {lo}-{hi}bp: slope diff',(b[-1],V[-1,-1]**.5,int(g.s.sum())))
if job=='reform':
    for lab,q in(('4h pre',(D.n==4)&~D.new),('4h post',(D.n==4)&D.new),('8h pre 1y',(D.n==8)&~D.new&(D.t>T_NEW-8760)),('4h pre 1y',(D.n==4)&~D.new&(D.t>T_NEW-8760)),('8h post',(D.n==8)&D.new)):
        E=edge_frame(D[q&D.set],'J',10); pr(lab+' raw kink',kink(E.assign(k=1.))); pr(lab+' placebo raw',kink(edge_frame(D[q&~D.set],'J',10).assign(k=1.)))
    # same clock hour: 04,12,20 UTC, 4h contracts settle, 8h contracts do not
    c=D.hr.isin([4,12,20]); pr('04/12/20: 4h (pays)',kink(edge_frame(D[c&(D.n==4)&D.set],'J',10))); pr('04/12/20: 8h (no payment)',kink(edge_frame(D[c&(D.n==8)&~D.set],'J',10)))
if job=='flow':
    tot=D.vbase; 
    for a,b,l in((-5,-1,'pre5'),(-1,0,'pre1'),(0,1,'post1'),(0,5,'post5')):
        ms=[m for m in VM if a<=m<b]
        D['sf']=(sum((2*D[f'tb{m}']-D[f'v{m}']) for m in ms)/len(ms)/tot).clip(-20,20); D['av']=(sum(D[f'v{m}'] for m in ms)/len(ms)/tot).clip(0,50)
        D['w']=1.; pr(f'{l} signed taker flow / base vol, settle',kink(edge_frame(D[D.set],'sf',10))); pr('   placebo',kink(edge_frame(D[~D.set],'sf',10)))
        ab=[]
        E=edge_frame(D[D.set],'av',10); E['y']*=E.edge; pr(f'{l} relative volume, settle',kink(E)); E=edge_frame(D[~D.set],'av',10); E['y']*=E.edge; pr('   placebo',kink(E))
if job=='mod':
    s=D[D.set]; s=s.assign(lv=s.groupby('t').vbase.rank(pct=True) if 0 else np.log10(s.vbase)); 
    for v in('lv','sg'):
        qs=pd.qcut(s[v],4,labels=False)
        for i in range(4): pr(f'{v} Q{i+1} (med {s[v][qs==i].median():.2f})',kink(edge_frame(s[qs==i],'J',10)))
    yr=dstr(s.t).dt.year
    for y in sorted(yr.unique()): pr(f'year {y}',kink(edge_frame(s[yr==y],'J',10)))
    D['ix']=D.x0.where(D.x0.abs()<300); D['pp']=(D.J+D.x0).where(lambda x:x.abs()<300); s=D[D.set]
    pr('index return',kink(edge_frame(s,'ix',10))); pr('perp raw return',kink(edge_frame(s,'pp',10)))
    lead=s.assign(pre=s['b-1']-s['b-6']); 
