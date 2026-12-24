"""R12, R13. Unpriced amount as a concave function of the payment, implied distribution of trading costs, and the spot share by size. Both samples, bootstrap over contracts."""
import sys; from lib import *; from scipy.optimize import nnls; from scipy.stats import chi2
src=open(ROOT+'/code/42_round3.py').read(); src=src[:src.index("if job=='cycle'")].replace('import sys; from lib import *; job=sys.argv[1]',''); job='costs'; exec(src)
D=cache(zmax=400); D=D[D.tot.notna()&D.n.isin([1,4,8])]; sg=np.sign(np.where(D.set,np.nan_to_num(D.F),D.z)); D['y']=D.tot*sg; D['yx']=D.mx*sg; D['d']=np.clip(D.z.abs()-5,0,None)
# control-hour reversion as a line in the distance beyond the edge, by side
for v in('y','yx'):
    for s in(1,-1):
        q=(np.sign(D.z)==s)&(D.d>0); c=D[q&~D.set]; X=np.c_[np.ones(len(c)),c.d]; W=np.sqrt(c.w.values)[:,None]; b=np.linalg.lstsq(X*W,c[v].values*W[:,0],rcond=None)[0]; i=D.index[q&D.set]; D.loc[i,v]=(D.loc[i,v]-b[0]-b[1]*D.loc[i,'d']).astype(np.float32)
S=D[D.set&(D.F.abs()>.05)].copy(); S['p']=S.F.abs(); S=S[S.p<=200]; S['u']=S.p-S.y
E=np.array([.05,.6,1.05,2,3.5,6,10,16,25,40,70,120,200]); nb=len(E)-1; S['b']=np.clip(np.digitize(S.p,E)-1,0,nb-1)
# contract-by-bin sums make the bootstrap cheap
us,si=np.unique(S.sid.values,return_inverse=True); id=si*nb+S.b.values; m=len(us)*nb; w=S.w.values.astype(float)
A={k:np.bincount(id,w*S[c].values.astype(float),m).reshape(-1,nb) for k,c in(('p','p'),('u','u'),('y','y'),('x','yx'))}; A['w']=np.bincount(id,w,m).reshape(-1,nb)
def stat(c): W=(A['w']*c[:,None]).sum(0); return {k:(A[k]*c[:,None]).sum(0)/W for k in('p','u','y','x')}
base=stat(np.ones(len(us))); rng=np.random.default_rng(3); B=[stat(rng.multinomial(len(us),np.ones(len(us))/len(us)).astype(float)) for _ in range(2000)]; se={k:np.std([b[k] for b in B],0) for k in base}; Cu=np.cov(np.array([b['u'] for b in B]).T)
K=np.array([.6,1.05,2,3.5,6,10,16,25,40,70,120,200.]); bas=lambda p:np.minimum(p[:,None],K)
def concave(p,u,e): a=nnls(bas(p)/e[:,None],u/e)[0]; return a
a=concave(base['p'],base['u'],se['u']); fit=bas(base['p'])@a; Q=(((base['u']-fit)/se['u'])**2).sum()
# bootstrap distribution of the distance under the concave null
Qb=[]
for b in B: ub=fit+(b['u']-base['u']); ab=concave(base['p'],ub,se['u']); Qb.append((((ub-bas(base['p'])@ab)/se['u'])**2).sum())
p=(np.array(Qb)>=Q).mean(); slopes=lambda a:np.array([a[j:].sum() for j in range(len(K))]); s0=slopes(a); sb=np.array([slopes(concave(b['p'],b['u'],se['u'])) for b in B]); M=json.load(open(ROOT+'/results/model_conf.json')); um=(np.sqrt((1+M['A'])**2+2*M['C']*base['p'])-(1+M['A']))/M['C']
O=pd.DataFrame(dict(lo=E[:-1],hi=E[1:],pay=base['p'],u=base['u'],u_se=se['u'],fit=fit,model=um,R=base['y'],R_se=se['y'],X=base['x'],X_se=se['x'],n=np.bincount(S.b,minlength=nb))); O['share']=O.X/O.R; O['share_se']=np.std([b['x']/b['y'] for b in B],0); O.to_csv(ROOT+'/results/round3_costs.csv',index=False); print(O.round(3).to_string())
sl=pd.DataFrame(dict(F=np.r_[0,K[:-1]],slope=s0,lo=np.quantile(sb,.025,0),hi=np.quantile(sb,.975,0),inv=1/np.maximum(s0,1e-9))); print(sl.round(3).to_string())
lin=np.polyfit(np.log(base['p'][5:]),base['x'][5:]/base['y'][5:],1); lb=[np.polyfit(np.log(base['p'][5:]),(b['x']/b['y'])[5:],1)[0] for b in B]
d=lambda x:x['x'][8:].sum()/x['y'][8:].sum()-x['x'][4:8].sum()/x['y'][4:8].sum()
r=dict(Q=Q,p=p,initial_slope=s0[0],initial_ci=np.quantile(sb[:,0],[.025,.975]).tolist(),share_log_slope=lin[0],share_log_slope_se=np.std(lb),share_diff=d(base),share_diff_ci=np.quantile([d(b) for b in B],[.025,.975]).tolist(),u_at={str(int(x)):float((bas(np.array([x*1.]))@a)[0]) for x in(1,5,10,20,50,100)}); sl.to_csv(ROOT+'/results/round3_cost_slopes.csv',index=False); json.dump(r,open(ROOT+'/results/round3_costs.json','w'),indent=1); print(json.dumps(r,indent=1))
