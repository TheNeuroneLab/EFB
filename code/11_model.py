"""Closed-form settlement pricing: u(1+A)+(C/2)u|u|=F, total response T=F-u, basis (1-rho)T, spot rho T. Joint fit to binned, control-adjusted moments."""
import sys; from lib import *; from scipy.optimize import least_squares
part=sys.argv[1]; T=pd.read_csv(f'{ROOT}/results/sec_{part}_shape.csv'); s=T[T['sample']=='set'].set_index('bin'); c=T[T['sample']=='ctl'].set_index('bin'); ix=s.index.intersection(c.index); s,c=s.loc[ix],c.loc[ix]
F=s.F.values; f0=np.average(F[np.abs(F)<=1.01]) if (np.abs(F)<=1.01).any() else 0
Tot=lambda F,A,C:np.sign(F)*(np.abs(F)-(np.sqrt((1+A)**2+2*C*np.abs(F))-(1+A))/C)
y=[(s[v]-c[v]).values for v in('J','mx')]; e=[np.maximum(np.hypot(s[v+'_se'],c[v+'_se']).values,.03) for v in('J','mx')]
def res(p,m):
    if m=='floor': A,C,r=np.exp(p[0]),np.exp(p[1]),p[2]; t=Tot(np.sign(F)*np.maximum(np.abs(F)-abs(p[5]),0),A,C)
    elif m=='full': A,C,r=np.exp(p[0]),np.exp(p[1]),p[2]; t=Tot(F,A,C)
    else: r=p[2]; t=p[0]*F
    return np.r_[((1-r)*t+p[3]-y[0])/e[0],(r*t+p[4]-y[1])/e[1]]
o={}
for m,x0 in(('full',[-.3,-1,.4,0,0]),('linear',[.6,0,.4,0,0]),('floor',[-.3,-1,.4,0,0,.5])):
    q=least_squares(res,x0,args=(m,),loss='soft_l1'); J=q.jac; V=np.linalg.pinv(J.T@J)
    o[m]=dict(p=q.x.tolist(),se=np.sqrt(np.diag(V)).tolist(),cost=q.cost,chi2=float((res(q.x,m)**2).sum()),nobs=2*len(F))
A,C,r=np.exp(o['full']['p'][0]),np.exp(o['full']['p'][1]),o['full']['p'][2]
o['A'],o['C'],o['rho'],o['beta0']=A,C,r,A/(1+A); o['beta']={str(x):float(1-1/np.sqrt((1+A)**2+2*C*x)) for x in(1,5,10,20,50,100)}; o['avg']={str(x):float(Tot(np.array([x*1.]),A,C)[0]/x) for x in(1,5,10,20,50,100)}
t=Tot(F,A,C); pd.DataFrame(dict(z=s.z.values,F=F,J=y[0],J_se=e[0],mx=y[1],mx_se=e[1],J_fit=(1-r)*t+o['full']['p'][3],mx_fit=r*t+o['full']['p'][4],N=s.N.values)).to_csv(f'{ROOT}/results/model_{part}.csv',index=False)
json.dump(o,open(f'{ROOT}/results/model_{part}.json','w'),indent=1); print(json.dumps(o,indent=1))
