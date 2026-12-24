"""R8. Specification curves for the kink, the response to large payments, and the joint regression. usage: 43_speccurve.py kink | large"""
import sys,itertools; from lib import *; src=open(ROOT+'/code/42_round3.py').read(); src=src[:src.index("if job=='cycle'")].replace('import sys; from lib import *; job=sys.argv[1]',''); job='speccurve_'+sys.argv[1]; exec(src); R=[]
P={'conf':cache(('conf',),zmax=405),'disc':cache(('disc',),zmax=405)}; P['both']=pd.concat([P['conf'],P['disc']],ignore_index=True)
W=lambda D,f:1/np.clip(D.sg.values,f,None)**2 if f else np.ones(len(D))
if sys.argv[1]=='kink':
    for p in('conf','disc'):
        D=P[p][P[p].z.abs()<=25]
        for f,h,tr,inn in itertools.product((0,.5,1,2),(5,10,15,20),(100,300),(3,5)):
            d=D[D.J.abs()<=tr]; d=d.assign(w=W(d,f)); E=edge_frame(d,'J',h,inn); b=dkink(E[E['set']],E[~E['set']]); R.append(dict(fam='kink',part=p,floor=f,h=h,trim=tr,inner=inn,est=b[0],se=b[1]))
else:
    for p in('conf','disc'):
        D=P[p][P[p].z.abs()>15]
        for f,lo,hi,tr in itertools.product((0,.5,1,2),(10,15,20,25),(100,195,395),(100,300)):
            d=D[(D.J.abs()<=tr)]; d=d.assign(w=W(d,f)); b=big(d,'tot',lo,hi); R.append(dict(fam='large',part=p,floor=f,lo=lo,hi=hi,trim=tr,est=b[0],se=b[1]))
            a,c=big(d,'tot',lo,hi,extra=True); R+=[dict(fam='joint payment',part=p,floor=f,lo=lo,hi=hi,trim=tr,est=a[0],se=a[1]),dict(fam='joint premium',part=p,floor=f,lo=lo,hi=hi,trim=tr,est=c[0],se=c[1])]
R=pd.DataFrame(R); R['t']=R.est/R.se; R.to_csv(f'{ROOT}/results/round3_speccurve_{sys.argv[1]}.csv',index=False)
for k,g in R.groupby(['fam','part']): print(k,len(g),'median',round(g.est.median(),3),'range',g.est.min().round(3),g.est.max().round(3),'share t>1.96',(g.t>1.96).mean().round(3),'t<-1.96',(g.t<-1.96).mean().round(3))
