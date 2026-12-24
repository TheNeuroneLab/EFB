"""Does the model fitted to payment size alone predict the 2025 formula change and the capped payments? Also the distribution of payments by size.
A, C and rho come from results/model_conf.json; nothing is re-estimated here."""
from lib import *
M=json.load(open(ROOT+'/results/model_conf.json')); print(M)
def get(d,ks):
    for k in ks:
        if k in d: return d[k]
A,C=get(M,('A',)),get(M,('C',)); Rf=lambda F:np.sign(F)*(np.abs(F)-(np.sqrt((1+A)**2+2*C*np.abs(F))-(1+A))/C)
P=[]
for i,p in enumerate(('disc','conf')):
    D=panel(p,['b-1','b0','x0']); D['sid']+=100000*(1-i); D['w']=1/np.clip(D.sg,2.,None)**2; D['part']=p; P.append(D[D.set])
D=pd.concat(P,ignore_index=True); O=[]
# predicted ratio: same regression as code/26, applied to the model response (control hours are zero in the model)
S=D[D.n.isin([4,8])&(D.z.abs()>5)&(D.z.abs()<205)]; c=S.groupby(['sid','n']).new.nunique(); c=set(c[c==2].index); S=S[[x in c for x in zip(S.sid,S.n)]]
for lo,hi in((0,25),(15,195)):
    r={}
    for n in(4,8):
        for new in(False,True):
            g=S[(S.n==n)&(S.new==new)]; sg=np.sign(g.z.values); z=np.abs(g.z.values)-5.; q=(z>lo)&(z<=hi); g=g[q]; sg=sg[q]; z=z[q]; e=(sg>0)*1.; X=np.c_[e,1-e,z]; y=Rf(g.F.values.astype(float))*sg; w=g.w.values.astype(float); r[n,new]=np.linalg.lstsq(X*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0][-1]
    for n in(4,8): O.append(dict(stat=f'model {lo}-{hi} {n}h before',v=r[n,False])); O.append(dict(stat=f'model {lo}-{hi} {n}h after',v=r[n,True])); O.append(dict(stat=f'model {lo}-{hi} {n}h ratio',v=r[n,True]/r[n,False]))
    O.append(dict(stat=f'model {lo}-{hi} did',v=(r[4,True]-r[4,False])-(r[8,True]-r[8,False])))
# size distribution, confirmation
g=D[D.part=='conf']; F=g.F.abs().values.astype(float); z=g.z.abs().values
for l,q in(('dead zone',z<=5),('edge to 15 bp beyond',(z>5)&(z<=20)),('more than 15 bp beyond',z>20)): O.append(dict(stat='share of settlements, '+l,v=q.mean())); O.append(dict(stat='share of absolute funding, '+l,v=F[q].sum()/F.sum()))
O.append(dict(stat='model absorption, equal weight',v=np.mean(np.abs(Rf(F[F>0.01]))/F[F>0.01]))); O.append(dict(stat='model absorption, payment weight',v=np.abs(Rf(F)).sum()/F.sum()))
O=pd.DataFrame(O); O.to_csv(ROOT+'/results/model_oos.csv',index=False); print(O.round(3).to_string())
