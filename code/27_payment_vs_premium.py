"""Added after S3 and S4: payment against premium in one regression. Settlement minus control; caps, intervals and the 2025 change separate the two."""
import sys; from lib import *; R=[]; p=sys.argv[1]
D=panel(p,['b-1','b0','x0']); D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx; D['w']=1/np.clip(D.sg,.5,None)**2
D=D[(D.z.abs()>20)&(D.z.abs()<=400)]; sg=np.sign(D.z.values); z=np.abs(D.z.values)-5.; e=(sg>0)*1.; u=1-e; s=D.set.values*1.; F=np.where(D.set,D.F.fillna(0).values*sg,0.)
c=np.corrcoef(F[s>0],z[s>0])[0,1]
for y in('J','mx','tot'):
    q=D[y].notna().values
    for lab,X in(('payment only',np.c_[e,u,e*z,u*z,e*s,u*s,F]),('premium only',np.c_[e,u,e*z,u*z,e*s,u*s,s*z]),('both',np.c_[e,u,e*z,u*z,e*s,u*s,F,s*z])):
        b,V=ols_cl(X[q],D[y].values[q].astype(float)*sg[q],D.w.values[q].astype(float),D.t.values[q].astype(np.int64),D.sid.values[q])
        for i in range(6,X.shape[1]): R.append(dict(sample=p,y=y,model=lab,var='payment' if lab!='premium only' and i==6 else 'premium',est=b[i],se=V[i,i]**.5,n=int((s[q]>0).sum()),corr=c))
R=pd.DataFrame(R); R['t']=R.est/R.se; R.to_csv(f'{ROOT}/results/round2_horse_{p}.csv',index=False); print(R.round(3).to_string())
