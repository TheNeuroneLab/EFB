"""(i) Falsification: settlement-minus-control slope INSIDE the dead zone, where the payment is constant. (ii) Where does the response start?
y = bin effects(z) shared by both hour types + a*set + beta*set*k*sgn(z)(|z|-tau)_+ , tau profiled, contract bootstrap. Exploratory (not in DESIGN.md)."""
import sys; from lib import *
part=sys.argv[1]; side=sys.argv[2] if len(sys.argv)>2 else 'both'; D=panel(part,['b-1','b0','x0']); D['J']=trim(D.b0-D['b-1']).astype(np.float32); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx; D=D[(D.z.abs()<=25)&D.tot.notna()][['t','sid','z','k','set','w','sg','J','tot']].reset_index(drop=True); out={}
if side!='both': D=D[(D.z>0) if side=='upper' else (D.z<0)].reset_index(drop=True)
for floor in((.5,2.) if side=='both' else ()):
    D['w']=1/np.clip(D.sg,floor,None)**2
    for y in('J','tot'):
        for lab,a in(('interior |z|<4',4.),('interior |z|<5',5.)):
            q=D.z.abs()<a; g=D[q]; s=g.set.values.astype(float); z=g.z.values.astype(float); X=np.c_[np.ones(len(z)),z,s,s*z]; b,V=ols_cl(X,g[y].values.astype(float),g.w.values.astype(float),g.t.values,g.sid.values)
            out[f'{y} floor{floor:g} {lab} slope difference']=[float(b[-1]),float(V[-1,-1]**.5)]; print(y,floor,lab,'slope diff %.4f (%.4f) t=%.2f'%(b[-1],V[-1,-1]**.5,b[-1]/V[-1,-1]**.5),flush=True)
D['w']=1/np.clip(D.sg,.5,None)**2; tau=np.arange(0,13,.5); B=np.clip(np.floor((D.z.values+25)*2),0,99).astype(int); ids,ix=np.unique(D.sid.values,return_inverse=True); n=len(ids)
az=np.abs(D.z.values); H=[(np.sign(D.z.values)*np.maximum(az-t,0)*D.k.values*D.set.values).astype(np.float64) for t in tau]; s=D.set.values.astype(float); w=D.w.values.astype(float)
g=np.random.default_rng(7); W=np.vstack([np.ones(n)]+[np.bincount(g.integers(0,n,n),minlength=n) for _ in range(500)])
c=ix*100+B; m=n*100; f=lambda v:np.bincount(c,v,m).reshape(n,100); sw,ss,=f(w),f(w*s)
for y in('J','tot'):
    v=D[y].values.astype(float); wy=f(w*v); wsy=np.bincount(ix,w*s*v,n); wss=np.bincount(ix,w*s*s,n); yy=np.bincount(ix,w*v*v,n); P=[(f(w*h),np.bincount(ix,w*h*h,n),np.bincount(ix,w*h*s,n),np.bincount(ix,w*h*v,n)) for h in H]; best=[];be=[];prof=None
    for r in range(len(W)):
        q=W[r]; S0=q@sw; S0[S0==0]=1; a=q@ss; yb=q@wy; ssr=[];bb=[]
        for (hb,hh,hs,hy) in P:   # partial out bin effects analytically
            h=q@hb; M=np.array([[q@wss-(a*a/S0).sum(),q@hs-(a*h/S0).sum()],[q@hs-(a*h/S0).sum(),q@hh-(h*h/S0).sum()]]); r_=np.array([q@wsy-(a*yb/S0).sum(),q@hy-(h*yb/S0).sum()]); b=np.linalg.solve(M,r_); bb.append(b[1]); ssr.append(-(b@r_))
        i=int(np.argmin(ssr)); best.append(tau[i]); be.append(bb[i]); prof=(ssr,bb) if r==0 else prof
    o=dict(tau=float(best[0]),tau_ci=[float(x) for x in np.percentile(best[1:],[2.5,97.5])],beta=float(be[0]),beta_ci=[float(x) for x in np.percentile(be[1:],[2.5,97.5])],share_tau_ge5=float(np.mean(np.array(best[1:])>=5)),profile=[[float(t),float(x-min(prof[0])),float(b)] for t,x,b in zip(tau,*prof)]); out[y+' threshold']=o; print(y,{k:v for k,v in o.items() if k!='profile'},flush=True)
json.dump(out,open(f'{ROOT}/results/threshold_{part}{'' if side=='both' else '_'+side}.json','w'),indent=1)
