"""S4: one stacked regression over the four interval-by-regime cells, two-way clustered, so the contrasts carry the right covariance."""
import sys; from lib import *; R=[]
def prep2(p):
    D=panel(p,['b-1','b0','x0']); D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx; D['w']=1/np.clip(D.sg,2.,None)**2; return D
P=[prep2(p) for p in('disc','conf')]; P[0]['sid']+=100000; D=pd.concat(P,ignore_index=True); D=D[D.n.isin([4,8])&(D.z.abs()<205)&(D.z.abs()>5)]
def joint(g,y,lo,hi):
    sg=np.sign(g.z.values); z=np.abs(g.z.values)-5; q=(z>lo)&(z<=hi)&g[y].notna().values; g=g[q]; sg=sg[q]; z=z[q].astype(float); e=(sg>0)*1.; u=1-e; s=g.set.values*1.; B=np.c_[e,u,e*z,u*z,e*s,u*s,s*z]
    c=[(g.n.values==n)&(g.new.values==w) for n in(4,8) for w in(False,True)]; X=np.concatenate([B*x[:,None] for x in c],1)
    b,V=ols_cl(X,g[y].values.astype(float)*sg,g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); j=[6,13,20,27]; return b[j],V[np.ix_(j,j)],[int((x&(s>0)).sum()) for x in c]
c=D[D.set].groupby(['sid','n']).new.nunique(); c=set(c[c==2].index); same=np.array([x in c for x in zip(D.sid.values,D.n.values)])
for lab,g in(('all',D),('same contracts',D[same]),('nine months',D[(D.t>T_NEW-6570)&(D.t<T_NEW+6570)])):
    for y in('J','mx','tot'):
        for lo,hi in((0,25),(15,195)):
            b,V,n=joint(g,y,lo,hi)
            for i,l in enumerate(('4h before','4h after','8h before','8h after')): R.append(dict(sample=lab,y=y,lo=lo,stat=l,est=b[i],se=V[i,i]**.5,n=n[i]))
            for l,i in(('4h',0),('8h',2)):
                r=b[i+1]/b[i]; d=np.zeros(4); d[i+1]=1/b[i]; d[i]=-r/b[i]; R.append(dict(sample=lab,y=y,lo=lo,stat=l+' ratio',est=r,se=(d@V@d)**.5,n=n[i]+n[i+1]))
            d=np.array([-1,1,1,-1.]); R.append(dict(sample=lab,y=y,lo=lo,stat='diff-in-diff',est=d@b,se=(d@V@d)**.5,n=sum(n)))
R=pd.DataFrame(R); R['t']=R.est/R.se; R.to_csv(ROOT+'/results/round2_reform_joint.csv',index=False); print(R.round(3).to_string())
