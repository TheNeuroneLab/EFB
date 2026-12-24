import sys; from lib import *
part=sys.argv[1]
D,S=prep(part,['b-6','b-3','b-2','b-11','b0','b1','b2','b4','b9','b14','b29','b59','bo0','p-1','p0','p4','p29'])
D=finalize(D); print(len(S),'contracts',len(D),'hours',int(D.set.sum()),'settlements; by regime'); print(D[D.set].groupby(['n','new']).size().to_dict())
D['J']=D.b0-D['b-1'];D['Jo']=D.bo0-D['b-1'];D['J5']=D.b4-D['b-1'];D['J30']=D.b29-D['b-1'];D['J60']=D.b59-D['b-1']
D['pre5']=D['b-1']-D['b-6'];D['pre10']=D['b-1']-D['b-11'];D['JP']=D.p0-D['p-1'];D['JP30']=D.p29-D['p-1']
D['round']=D.b4-D['b-6']
Y=['Jo','J','JP','J5','J30','J60','pre5','pre10','round','JP30']
for y in Y: D.loc[D[y].abs()>100,y]=np.nan
Se,Pl=D[D.set],D[~D.set&D.R.notna()]
def row(lab,E): b,s,n=kink(E); return f'{lab}: {b:+.3f} ({s:.3f}) t={b/s:+.1f} n={n}'
print('first stage F:',row('F',edge_frame(Se.assign(Fy=Se.F),'Fy',10)))
for y in Y:
    print('%-6s'%y,row('settle h10',edge_frame(Se,y,10)),'|',row('placebo h10',edge_frame(Pl,y,10)),'|',row('h5',edge_frame(Se,y,5)),'|',row('h20',edge_frame(Se,y,20)))
print('by regime, J, h=10')
for (n,new),g in Se.groupby(['n','new']): 
    E=edge_frame(g,'J',10); print(n,new,row('beta',E),'| raw kink %.3f'%(kink(E.assign(k=1.))[0])); 
for e in(1,-1): print('edge',e,row('beta',edge_frame(Se,'J',10).query('edge==@e')))
