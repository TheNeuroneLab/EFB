"""R10 tests: one-second event study, perpetual and spot, settlement against the same contract two hours later."""
from lib import *; O=ROOT+'/data/ticks'; E=pd.read_csv(O+'/events.csv'); W=[];ix=[]
for f in sorted(glob.glob(O+'/win_*.npz')): z=np.load(f); W.append(z['W']); ix.append(z['ix'])
W=np.concatenate(W); E=E.loc[np.concatenate(ix)].reset_index(drop=True); s=np.sign(E.F.values); F=E.F.abs().values; Z=300; print(len(E),E.s.nunique())
def px(a):                                                    # last traded price carried forward, bp relative to the last trade before T
    a=np.log(pd.DataFrame(a).ffill(axis=1).values)*1e4; return a-a[:,[Z-1]]
P={('perp',0):px(W[:,0,:,0]),('spot',0):px(W[:,1,:,0]),('perp',1):px(W[:,2,:,0]),('spot',1):px(W[:,3,:,0])}
ok=np.isfinite(P['perp',0][:,Z-61])&np.isfinite(P['spot',0][:,Z-61])&np.isfinite(P['perp',1][:,Z-61])&np.isfinite(P['spot',1][:,Z-61]); vol=np.nanstd(np.diff(P['perp',0][:,:Z:10]),axis=1); w=1/np.clip(vol,np.nanquantile(vol,.1),None)**2; w=np.where(np.isfinite(w),w,0); print('complete',ok.sum())
def cm(y,q,w=w):
    q=q&np.isfinite(y); w=w[q]; y=y[q]; m=np.average(y,weights=w); g=np.unique(E.t.values[q],return_inverse=True)[1]; return m,np.sqrt((np.bincount(g,w*(y-m))**2).sum())/w.sum(),int(q.sum())
def slope(y,q):                                               # through the payment, per unit
    q=q&np.isfinite(y)&(np.abs(y)<600); b,V=ols_cl(np.c_[np.ones(q.sum()),F[q]],y[q],w[q],E.t.values[q].astype(np.int64),E.sid.values[q]); return b[1],V[1,1]**.5,int(q.sum())
R=[]; mF=np.average(F[ok],weights=w[ok])
for m in('perp','spot'):
    for c in(0,1):
        for j in[-60,-45,-30,-20,-15,-10,-5,-3,-2,-1,0,1,2,3,4,5,7,10,15,20,30,45,60,90,120,180,300]:
            y=P[m,c][:,Z+j]*s; a=cm(np.where(np.abs(y)<600,y,np.nan),ok); R.append(dict(stat='path',market=m,placebo=c,sec=j,est=a[0],se=a[1],N=a[2]))
        for j in(0,1,2,5,10,30,59): a=slope(P[m,c][:,Z+j]*s,ok); R.append(dict(stat='slope on payment',market=m,placebo=c,sec=j,est=a[0],se=a[1],N=a[2]))
    im=W[:,0 if m=='perp' else 1,:,2]; v=W[:,0 if m=='perp' else 1,:,1]; b0=np.nanmean(np.nan_to_num(v[:,Z-240:Z-60]),1)
    for a,b in[(-60,-30),(-30,-10),(-10,-5),(-5,-2),(-2,0),(0,1),(1,2),(2,5),(5,10),(10,20),(20,40),(40,60)]:
        x=np.nansum(im[:,Z+a:Z+b],1)*s; vv=np.nansum(v[:,Z+a:Z+b],1); q=ok&(vv>0); r=cm(100*x/np.where(vv>0,vv,1),q,np.ones(len(E))); R.append(dict(stat='imbalance',market=m,placebo=0,sec=a,sec2=b,est=r[0],se=r[1],N=r[2]))
        g=np.log((vv/(b-a)+1)/(b0+1)); r=cm(g,ok,np.ones(len(E))); R.append(dict(stat='log volume rate',market=m,placebo=0,sec=a,sec2=b,est=r[0],se=r[1],N=r[2]))
# lead and lag: share of the 60-second move reached by second j, and perp minus spot in the first seconds
for m in('perp','spot'):
    f=cm(P[m,0][:,Z+59]*s,ok)[0]
    for j in(0,1,2,5,10,30): R.append(dict(stat='share of 60s move',market=m,placebo=0,sec=j,est=cm(P[m,0][:,Z+j]*s,ok)[0]/f,se=np.nan,N=int(ok.sum())))
R=pd.DataFrame(R); R['meanF']=mF; R.to_csv(ROOT+'/results/round3_ticks.csv',index=False); print('mean payment',mF); print(R[R.stat!='path'].round(3).to_string()); print(R[R.stat=='path'].pivot_table(index='sec',columns=['market','placebo'],values=['est','se']).round(2).to_string())
