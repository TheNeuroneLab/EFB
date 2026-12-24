"""S3, S4, S5. usage: 21_caps_reform.py {caps|reform|years}"""
import sys; from lib import *; job=sys.argv[1]; R=[]
def add(t,b,**k): R.append(dict(test=t,est=float(b[0]),se=float(b[1]),t=float(b[0]/b[1]),n=int(b[2]),**k))
def prep2(p,floor=None):
    D=panel(p,['b-1','b0','x0']); D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx
    if floor: D['w']=1/np.clip(D.sg,floor,None)**2
    return D
def slopes(D,y,xcol,lo,hi,drop=None,scale=1.):
    """settlement-minus-control slope of y on xcol (signed) with side-specific control function of z"""
    o=[]
    for sg in(1,-1):
        z=D.z.values*sg-5; q=(z>lo)&(z<=hi)&D[y].notna().values
        if drop is not None: q&=~drop
        o.append(pd.DataFrame(dict(z=z[q],y=D[y].values[q]*sg,s=D.set.values[q].astype(float),x=np.where(D.set.values[q],D[xcol].values[q]*sg,0.)*scale,w=D.w.values[q],t=D.t.values[q],sid=D.sid.values[q],e=float(sg>0))))
    g=pd.concat(o).astype(float); u=1-g.e; X=np.c_[g.e,u,g.e*g.z,u*g.z,g.e*g.s,u*g.s,g.x]; b,V=ols_cl(X,g.y.values,g.w.values,g.t.values,g.sid.values.astype(int)); return b[-1],V[-1,-1]**.5,int(g.s.sum())
if job=='caps':
    D=prep2('conf'); fh=(D.R+np.clip(D.I-D.R,-5,5))*D.k; capped=(D.set&(D.F.abs()<fh.abs()-1)&(D.z.abs()>20)).values; D['fh']=fh; D['Fa']=D.F.where(D.set,0)
    for y in('J','mx','tot'):
        add(f'{y}: slope on k*z (paper)',slopes(D,y,'fh',15,195)); add(f'{y}: slope on actual payment',slopes(D,y,'Fa',15,195)); add(f'{y}: slope on actual payment, capped settlements dropped',slopes(D,y,'Fa',15,195,capped))
        # horse race among large settlements: actual payment vs formula payment without the cap, wide range so that capped cases are informative
        S=D[D.set&(D.z.abs()>20)&(D.z.abs()<1000)&D[y].notna()].copy(); sg=np.sign(S.z.values); X=np.c_[sg>0,sg<0,S.F.values*sg,(S.fh.values-S.F.values)*sg].astype(float); b,V=ols_cl(X,S[y].values.astype(float)*sg,S.w.values.astype(float),S.t.values,S.sid.values)
        add(f'{y}: horse race, actual payment',(b[2],V[2,2]**.5,len(S))); add(f'{y}: horse race, amount removed by cap',(b[3],V[3,3]**.5,int(capped.sum())))
    # matched comparison: capped settlement vs uncapped with similar premium
    S=D[D.set&(D.z.abs()>20)&(D.z.abs()<400)&D.tot.notna()].copy(); S['cap']=capped[S.index.values] if S.index.max()<len(capped) else False; S['zb']=pd.cut(S.z.abs(),[20,30,45,60,80,100,130,170,220,300,400],labels=False)
    print(S.groupby(['zb','cap']).apply(lambda g:pd.Series(dict(n=len(g),absz=g.z.abs().mean(),paid=(g.F*np.sign(g.z)).mean(),formula=(g.fh*np.sign(g.z)).mean(),J=np.average(g.J*np.sign(g.z),weights=g.w),tot=np.average(g.tot*np.sign(g.z),weights=g.w)))).round(1).to_string())
if job=='reform':
    P=[prep2(p,2.) for p in('disc','conf')]; P[0]['sid']+=100000; D=pd.concat(P,ignore_index=True); D=D[(D.n.isin([4,8]))&(D.z.abs()<205)]; D['zz']=D.z-np.sign(D.z)*5
    for y in('J','tot'):
        for lo,hi in((0,15),(0,25),(15,195)):
            r={}
            for n in(4,8):
                for new in(False,True):
                    b=slopes(D[(D.n==n)&(D.new==new)],y,'zz',lo,hi); r[n,new]=b; add(f'{y} {lo}-{hi} raw slope {n}h {"after" if new else "before"}',b)
            for n in(4,8):
                a,b=r[n,True],r[n,False]; q=a[0]/b[0]; add(f'{y} {lo}-{hi} ratio after/before {n}h',(q,abs(q)*np.hypot(a[1]/a[0],b[1]/b[0]),a[2]+b[2]))
            d=(r[4,True][0]-r[4,False][0])-(r[8,True][0]-r[8,False][0]); add(f'{y} {lo}-{hi} difference in differences',(d,np.sqrt(sum(v[1]**2 for v in r.values())),sum(v[2] for v in r.values())))
if job=='years':
    D=prep2('conf'); D['Fa']=D.F.where(D.set,0); yr=dstr(D.t).dt.year
    for y in range(2020,2027):
        for v in('J','mx','tot'): add(f'{v} {y}',slopes(D[yr==y],v,'Fa',15,195))
R=pd.DataFrame(R); R.to_csv(f'{ROOT}/results/round2_{job}.csv',index=False); print(R.round(3).to_string())
