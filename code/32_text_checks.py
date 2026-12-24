"""Two facts quoted in the text: sign split on the payment made, by sample; share of large payments reduced by a cap, by interval and regime."""
from lib import *
def get(p):
    D=panel(p,['b-1','b0','x0']); D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx; D['w']=1/np.clip(D.sg,.5,None)**2; return D[(D.z.abs()>20)&(D.z.abs()<=200)]
P={p:get(p) for p in('disc','conf')}; R=[]
for p,D in P.items():
    for l,q in(('positive',D.z>0),('negative',D.z<0)):
        g=D[q]; z=g.z.abs().values-5; s=g.set.values*1.; sg=np.sign(g.z.values); F=np.where(s>0,g.F.fillna(0)*sg,0)
        for y in('J','mx','tot'):
            k=g[y].notna().values; b,V=ols_cl(np.c_[np.ones(len(z)),z,s,F][k].astype(float),(g[y].values*sg)[k].astype(float),g.w.values[k].astype(float),g.t.values[k].astype(np.int64),g.sid.values[k]); R.append(dict(stat=f'{p} {l} {y}',est=b[3],se=V[3,3]**.5,n=int(s[k].sum())))
D=pd.concat(P.values()); S=D[D.set]; fh=(S.R+np.clip(S.I-S.R,-5,5))*S.k; cap=S.F.abs()<fh.abs()-1
for n in(4,8):
    for new in(False,True): q=(S.n==n)&(S.new==new); R.append(dict(stat=f'capped share {n}h {"after" if new else "before"}',est=cap[q].mean(),se=np.nan,n=int(q.sum()))); R.append(dict(stat=f'payment lost to caps, share of formula payment {n}h {"after" if new else "before"}',est=1-S.F[q].abs().sum()/fh[q].abs().sum(),se=np.nan,n=int(q.sum())))
R=pd.DataFrame(R); R.to_csv(ROOT+'/results/text_checks.csv',index=False); print(R.round(3).to_string())
