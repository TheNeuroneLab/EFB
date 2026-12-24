"""Data for the round-2 figures and sign splits. usage: 28_round2_figdata.py reform | caps | spot | sign"""
import sys; from lib import *; job=sys.argv[1]
def prep(parts,floor):
    P=[]
    for i,p in enumerate(parts):
        D=panel(p,['b-1','b0','x0']); D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx; D['w']=1/np.clip(D.sg,floor,None)**2; D['sid']+=100000*i; P.append(D)
    return pd.concat(P,ignore_index=True)
def cmean(y,w,t):
    m=np.average(y,weights=w); u=w*(y-m); return m,np.sqrt((np.bincount(np.unique(t,return_inverse=True)[1],u)**2).sum())/w.sum()
if job in('reform','caps'):
    D=prep(('disc','conf'),2.) if job=='reform' else prep(('conf',),.5); D=D[(D.z.abs()>5)&D.tot.notna()]; sg=np.sign(D.z); D['d']=D.z.abs()-5; D['y']=D.tot*sg; D['pay']=D.F*sg; O=[]
    if job=='reform':
        E=[0,5,10,20,35,60,100,195]; G=[('4h before',(D.n==4)&~D.new),('4h after',(D.n==4)&D.new),('8h before',(D.n==8)&~D.new),('8h after',(D.n==8)&D.new)]
    else:
        E=[15,25,40,60,95,150,250,400]; fh=(D.R+np.clip(D.I-D.R,-5,5))*D.k; cap=D.set&(D.F.abs()<fh.abs()-1); G=[('capped',~D.set|cap),('uncapped',~D.set|(D.set&~cap))]
    for l,q in G:
        g=D[q]
        for a,b in zip(E[:-1],E[1:]):
            h=g[(g.d>a)&(g.d<=b)]; s=h[h.set]; c=h[~h.set]; m,e=cmean(s.y.values.astype(float),s.w.values.astype(float),s.t.values); m0,e0=cmean(c.y.values.astype(float),c.w.values.astype(float),c.t.values)
            O.append(dict(g=l,lo=a,hi=b,d=np.average(s.d,weights=s.w),pay=np.average(s.pay,weights=s.w),y=m-m0,se=np.hypot(e,e0),n=len(s)))
    O=pd.DataFrame(O); O.to_csv(f'{ROOT}/results/fig_{job}.csv',index=False); print(O.round(2).to_string())
if job=='spot':
    P=np.load(ROOT+'/results/round2_spot_path.npz')['P'].astype(float); E=pd.read_csv(ROOT+'/data/spot_large/events.csv'); t=E.t.values.astype(int); s,F,w=P[:,0],P[:,1],np.nan_to_num(P[:,2]); c=P[:,3:124]*s[:,None]; im=P[:,124:]*s[:,None]; O=[]
    ok=np.abs(P[:,63])<500
    for m in(-60,-45,-30,-20,-15,-10,-7,-5,-4,-3,-2,-1,0,1,2,3,4,6,9,14,19,29,44,59):
        j=m+60; q=ok&np.isfinite(c[:,j]); a,b=cmean(c[q,j],w[q],t[q]); q2=np.isfinite(im[:,j]); d,e=cmean(im[q2,j],np.ones(q2.sum()),t[q2]); O.append(dict(m=m,price=a,price_se=b,imb=100*d,imb_se=100*e,n=int(q.sum())))
    O=pd.DataFrame(O); O['meanF']=np.average(F[ok],weights=w[ok]); O.to_csv(ROOT+'/results/fig_spot.csv',index=False); print(O.round(2).to_string()); print('share negative',(s<0).mean())
if job=='sign':
    D=prep(('disc','conf'),.5); D=D[(D.z.abs()>20)&(D.z.abs()<=200)]; R=[]
    for l,q in(('positive',D.z>0),('negative',D.z<0)):
        g=D[q]; z=g.z.abs().values-5; s=g.set.values*1.; sg=np.sign(g.z.values); F=np.where(s>0,g.F.fillna(0)*sg,0)
        for y in('J','mx','tot'):
            k=g[y].notna().values; b,V=ols_cl(np.c_[np.ones(len(z)),z,s,F][k].astype(float),(g[y].values*sg)[k].astype(float),g.w.values[k].astype(float),g.t.values[k].astype(np.int64),g.sid.values[k]); R.append(dict(sign=l,y=y,est=b[3],se=V[3,3]**.5,n=int(s[k].sum())))
    R=pd.DataFrame(R); R.to_csv(ROOT+'/results/round2_sign.csv',index=False); print(R.round(3).to_string())
