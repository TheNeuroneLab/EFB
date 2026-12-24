import sys; from lib import *
part,job=sys.argv[1:3]
X_=[f'x{o}' for o in OFF]; B_=[f'b{o}' for o in OFF]
D,S=prep(part,X_+[b for b in B_ if b!='b-1']); D=finalize(D)
btc=D[D.sid==S.index('BTCUSDT')].drop_duplicates('t').set_index('t') if 'BTCUSDT' in S else None
def pr(l,b): print(f'{l:46s} {b[0]:+.3f} ({b[1]:.3f}) t={b[0]/b[1]:+5.1f} n={b[2]}',flush=True)
def adj(c):      # contract index move minus the precision-weighted mean move of all contracts at that hour (leave-in)
    y=D[c].where(D[c].abs()<500); w=D.w.where(y.notna(),0); num=(y.fillna(0)*w).groupby(D.t).transform('sum'); den=w.groupby(D.t).transform('sum'); return y-num/den
if job=='kink':
    for c in('x-11','x-6','x-2','x0','x1','x4','x14','x29','x59'):
        s=-1 if '-' in c else 1; D['raw']=(D[c]*s).where(D[c].abs()<500); D['ma']=adj(c)*s
        for y in('raw','ma'):
            pr(f'{c} {y} settle',kink(edge_frame(D[D.set],y,10))); pr(f'{c} {y} placebo',kink(edge_frame(D[~D.set],y,10)))
if job=='edges':
    D['ma']=adj('x0'); D['raw']=D.x0.where(D.x0.abs()<500)
    for y in('raw','ma'):
        E=edge_frame(D[D.set],y,10); 
        for e in(1,-1): pr(f'x0 {y} edge {e}',kink(E[E.edge==e]))
        for h in(3,5,20): pr(f'x0 {y} h={h}',kink(edge_frame(D[D.set],y,h)))
        for n in(4,8): pr(f'x0 {y} n={n}',kink(E[E.n==n]))
    yr=dstr(D.t).dt.year
    for q in sorted(yr.unique()): pr(f'x0 ma {q}',kink(edge_frame(D[D.set&(yr==q)],'ma',10)))
    hh=D.t%24
    for q in(0,8,16): pr(f'x0 ma clock {q}',kink(edge_frame(D[D.set&(hh==q)],'ma',10)))
if job=='shape':
    D['ma']=adj('x0'); D['raw']=D.x0.where(D.x0.abs()<500); D['J']=(D.b0-D['b-1']).where(lambda x:x.abs()<500); z=D.R-D.I
    D['bin']=pd.cut(z,[-200,-100,-60,-30,-20,-15,-10,-8,-6,-5,-4,-2,0,2,4,5,6,8,10,15,20,30,60,200])
    r={}
    for (b,s),g in D[D.J.notna()&D.ma.notna()].groupby(['bin','set'],observed=True):
        r[(b,s)]=dict(ma=np.average(g.ma,weights=g.w),se=np.sqrt((g.w**2*g.ma**2).sum())/g.w.sum(),raw=np.average(g.raw,weights=g.w),J=np.average(g.J,weights=g.w))
    print(pd.DataFrame(r).T.unstack().round(2).to_string())
