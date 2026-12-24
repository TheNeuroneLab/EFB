"""S4 check: contracts observed both before and after the change, and a 9-month window. Raw slope on premium beyond the edge."""
import importlib.util,sys; sys.argv=['x','none']; from lib import *
_s=importlib.util.spec_from_file_location('c',ROOT+'/code/21_caps_reform.py'); src=open(ROOT+'/code/21_caps_reform.py').read().split("if job=='caps'")[0]; exec(src.replace('from lib import *; ',''))
P=[prep2(p,2.) for p in('disc','conf')]; P[0]['sid']+=100000; D=pd.concat(P,ignore_index=True); D=D[D.n.isin([4,8])&(D.z.abs()<205)&(D.z.abs()>5)]; D['zz']=D.z-np.sign(D.z)*5
for lab,G in(('same contracts',None),('nine months each side',(T_NEW-6570,T_NEW+6570))):
    g=D if G is None else D[(D.t>G[0])&(D.t<G[1])]
    if G is None:
        c=g[g.set].groupby(['sid','n']).new.nunique(); c=set(c[c==2].index); g=g[[x in c for x in zip(g.sid,g.n)]]
    for lo,hi in((0,25),(15,195)):
        r={(n,w):slopes(g[(g.n==n)&(g.new==w)],'tot','zz',lo,hi) for n in(4,8) for w in(False,True)}
        for n in(4,8):
            a,b=r[n,True],r[n,False]; add(f'{lab} {lo}-{hi} {n}h before',b); add(f'{lab} {lo}-{hi} {n}h after',a); add(f'{lab} {lo}-{hi} {n}h ratio',(a[0]/b[0],abs(a[0]/b[0])*np.hypot(a[1]/a[0],b[1]/b[0]),a[2]+b[2]))
        add(f'{lab} {lo}-{hi} difference in differences',((r[4,True][0]-r[4,False][0])-(r[8,True][0]-r[8,False][0]),np.sqrt(sum(v[1]**2 for v in r.values())),sum(v[2] for v in r.values())))
R=pd.DataFrame(R); R.to_csv(ROOT+'/results/round2_reform_same.csv',index=False); print(R.round(3).to_string())
