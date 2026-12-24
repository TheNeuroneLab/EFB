"""Which published formula generated each settlement? error of every candidate by interval and quarter."""
import sys; from lib import *
part=sys.argv[1]; D,S=load(part,['t','F','n','P1','P4','P8','Q1','Q4','Q8'],True)
D=D[D.n.isin([1,2,4,8])]; D['q']=dstr(D.t).dt.to_period('Q').astype(str); D['new']=D.t>=T_NEW
res=[]
for n in(1,4,8):
    d=D[D.n==n]; 
    for av in 'PQ':
        p=d[f'{av}{n}']
        for iu,I in(('I8',1.),('In',n/8),('0',0.)):
            for sc,k in(('scaled',n/8),('unscaled',1.)):
                if n==8 and (iu=='In' or sc=='unscaled'): continue
                h=(p+np.clip(I-p,-5,5))*k; e=(h-d.F).abs(); out=(p-I).abs()>5
                r=pd.DataFrame(dict(q=d.q,new=d.new,e=e,ok=e<.25,out=out,eo=e.where(out)))
                g=r.groupby(['new']).agg(N=('e','size'),med=('e','median'),ok=('ok','mean'),share_out=('out','mean'),med_out=('eo','median')).reset_index()
                g['n']=n;g['avg']=av;g['I']=iu;g['sc']=sc; res.append(g)
R=pd.concat(res); pd.set_option('display.width',200); print(R.sort_values(['n','new','ok'],ascending=[1,1,0]).groupby(['n','new']).head(4).round(3).to_string())
print(D.groupby(['n','new']).size())
print('most common F by n/new'); print(D.groupby(['n','new']).F.apply(lambda x:x.round(3).value_counts(normalize=True).head(4)).round(3).to_string())
