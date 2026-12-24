"""H1-H8 exactly as frozen in DESIGN.md. usage: 08_confirm.py {disc|conf|all}"""
import sys; from lib import *; from scipy.stats import norm
part=sys.argv[1]; D=panel(part,['b-6','b-1','b0','x0','v0','vbase'])
D['J']=trim(D.b0-D['b-1']); D['pre']=trim(D['b-1']-D['b-6']); D['mx']=mktadj(D,'x0'); D['rx']=trim(D.x0); D['rv']=(D.v0/D.vbase).clip(0,50)
S,C=D[D.set],D[~D.set]; R=[]
def add(h,l,b,null=0): z=(b[0]-null)/b[1]; R.append(dict(H=h,label=l,est=b[0],se=b[1],null=null,z=z,p=2*norm.sf(abs(z)),n=b[2]))
Es,Ec=edge_frame(S,'J',10),edge_frame(C,'J',10); add('H1','kink J, settlement',kink(Es)); add('-','kink J, control hours',kink(Ec)); add('H2','kink difference',dkink(Es,Ec)); add('H3','kink J vs 1',kink(Es),1)
add('H4','large payments J',stakes(D,'J')); add('H4b','large payments J vs 1',stakes(D,'J'),1)
add('H5','anticipation',kink(edge_frame(S,'pre',10))); add('-','anticipation control',kink(edge_frame(C,'pre',10)))
add('H6a','index mkt-adj kink',kink(edge_frame(S,'mx',10))); add('-','index mkt-adj control',kink(edge_frame(C,'mx',10))); add('-','index raw kink',kink(edge_frame(S,'rx',10))); add('-','index raw control',kink(edge_frame(C,'rx',10)))
add('H6b','large payments index mkt-adj',stakes(D,'mx')); add('-','large payments index raw',stakes(D,'rx'))
Ev=edge_frame(S,'rv',10); Ev['y']*=Ev.edge; add('H7','volume kink',kink(Ev)); Ev=edge_frame(C,'rv',10); Ev['y']*=Ev.edge; add('-','volume control',kink(Ev))
def raw(q): return kink(edge_frame(S[q],'J',10).assign(k=1.))
a,b,c,d=[raw((S.n==n)&(S.new==w)) for n,w in((4,True),(4,False),(8,True),(8,False))]
for l,x in(('4h after',a),('4h before',b),('8h after',c),('8h before',d)): add('-','raw kink '+l,x)
add('H8','reform diff-in-kinks',((a[0]-b[0])-(c[0]-d[0]),sum(x[1]**2 for x in(a,b,c,d))**.5,a[2]+b[2]+c[2]+d[2]))
R=pd.DataFrame(R); m=R.H.isin(['H1','H2','H3','H4','H5','H6a','H6b','H7','H8']); q=R[m].sort_values('p'); 
R.loc[q.index,'holm']=np.minimum(1,np.maximum.accumulate(q.p.values*np.arange(len(q),0,-1)))
R.to_csv(f'{ROOT}/results/confirm_{part}.csv',index=False); print(part,D.sid.nunique(),'contracts',len(S),'settlements',len(C),'control hours'); print(R.round(4).to_string())
