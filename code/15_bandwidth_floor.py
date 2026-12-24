"""Bandwidth profile with capped precision weights, and the profile implied by the fitted size-dependent response."""
import sys; from lib import *
part=sys.argv[1]; D=panel(part,['b-1','b0'],8); D['J']=trim(D.b0-D['b-1']); D=D[D.z.abs()<26]; R=[]
for c in(.5,2.):
    D['w']=1/np.clip(D.sg,c,None)**2
    for h in(3,4,5,6,8,10,15,20):
        for l,q in(('set',D.set),('ctl',~D.set)):
            k=kink(edge_frame(D[q],'J',h)); R.append(dict(floor=c,h=h,sample=l,est=k[0],se=k[1],t=k[0]/k[1]))
R=pd.DataFrame(R); R.to_csv(f'{ROOT}/results/bwfloor_{part}.csv',index=False); print(R[R['sample']=='set'].round(3).to_string()); print(R[(R['sample']=='ctl')&(R.floor==2)].round(3).to_string())
