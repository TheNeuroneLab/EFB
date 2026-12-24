import sys; from lib import *
rows=[]
for j,f in enumerate(sorted(glob.glob(ROOT+'/data/bybit/*.npz'))):
    z=np.load(f); F,p,b,x,v=(z[c] for c in('F','p','b','x','v')); H=np.arange(len(F))*60; t0=1727740800000//3600000
    n=pd.Series(np.where(~np.isnan(F),np.arange(len(F)),np.nan)); nn=(n-n.ffill().shift()).round().bfill(limit=8).values
    P={}
    for h in(1,4,8):
        L=60*h; w=np.arange(1,L+1)/(L*(L+1)/2); q=np.full(len(H),np.nan); r=q.copy(); g=H>=L; ix=H[g][:,None]+np.arange(-L,0); q[g]=p[ix]@w; r[g]=p[ix].mean(1); P[h]=(q,r)
    at=lambda a,o:np.where((H+o>=0)&(H+o<len(a)),a[np.clip(H+o,0,len(a)-1)],np.nan)
    d=pd.DataFrame(dict(t=t0+np.arange(len(F)),sid=j,F=F,n=nn,bm=at(b,-1),b0=at(b,0),b6=at(b,-6),x0=at(x,0)-at(x,-1),m2=at(b,-2),m3=at(b,-3)))
    for h in(1,4,8): d[f'P{h}'],d[f'Q{h}']=P[h]
    rows.append(d)
D=pd.concat(rows,ignore_index=True); D=D[D.n.isin([1,4,8])]; D['set']=D.F.notna(); D['n']=D.n.astype(int)
S=D[D.set]; print('formula check (median abs error, share < 0.5bp)')
best={}
for n in(1,4,8):
    d=S[S.n==n]
    for a in 'PQ':
        for l,I,k in(('In,unscaled',n/8,1.),('I8,scaled',1.,n/8)):
            if len(d): h=(d[f'{a}{n}']+np.clip(I-d[f'{a}{n}'],-5,5))*k; e=(h-d.F).abs(); best[n]=max(best.get(n,(0,)),((e<.5).mean(),a,I,k)); print(n,a,l,len(d),round(e.median(),3),round((e<.5).mean(),3))
D['R']=np.nan; D['I']=1.; D['k']=1.
for n,(sh,a,I,k) in best.items(): q=D.n==n; D.loc[q,'R']=D.loc[q,f'{a}{n}']; D.loc[q,'I']=I; D.loc[q,'k']=k
D['ym']=(dstr(D.t).dt.year*12+dstr(D.t).dt.month).astype(int); fh=(D.R+np.clip(D.I-D.R,-5,5))*D.k; D['ms']=((D.F-fh).abs()<.5).where(D.set).astype(float).groupby([D.sid,D.ym]).transform('mean')
D['dq']=(D.m2-D.m3).abs(); s=D.groupby(['sid','ym']).dq.mean().rename('sg').reset_index(); s['ym']+=1; D=D.merge(s,on=['sid','ym'],how='left'); D['w']=1/np.clip(D.sg,.5,None)**2
D=D[(D.ms>=.8)&D.w.notna()]; D['z']=D.R-D.I; D['new']=True; D['J']=trim(D.b0-D.bm); D['pre']=trim(D.bm-D.b6); D['mx']=mktadj(D,'x0'); R=[]
Q=D.rename(columns=dict(bm='b-1')); np.savez(ROOT+'/data/panel/bybit_0.npz',**{c:Q[c].values for c in('t','sid','F','R','k','I','n','new','set','w','sg','ym','b-1','b0','x0')})
print(D.sid.nunique(),'contracts',int(D.set.sum()),'settlements',int((~D.set).sum()),'control')
def add(l,b): R.append(dict(label=l,est=b[0],se=b[1],t=b[0]/b[1],n=b[2]))
for h in(5,10,20): add(f'kink J set h={h}',kink(edge_frame(D[D.set],'J',h))); add(f'kink J ctl h={h}',kink(edge_frame(D[~D.set],'J',h)))
add('kink difference',dkink(edge_frame(D[D.set],'J',10),edge_frame(D[~D.set],'J',10))); add('anticipation',kink(edge_frame(D[D.set],'pre',10)))
add('large payments J',stakes(D,'J')); add('index mkt-adj kink',kink(edge_frame(D[D.set],'mx',10))); add('large index mkt-adj',stakes(D,'mx'))
R=pd.DataFrame(R); R.to_csv(ROOT+'/results/bybit.csv',index=False); print(R.round(3).to_string())
