"""Diagnostics for G7. No prediction is re-specified: N4 is printed with the right coefficient, the panel is compared with November, and the same estimators run on every earlier 22-day window under the current formula."""
from r4lib import *; from concurrent.futures import ProcessPoolExecutor
def run(a):
    lab,D=a; E1,E0=edge_frame(D[D.set],'J',10),edge_frame(D[~D.set],'J',10); k=dkink(E1,E0); r=dict(window=lab,contracts=D.sid.nunique(),settle=int(D.set.sum()),kink=k[0],kink_se=k[1])
    for y in('tot','mx'): b=big(D,y); r[y]=b[0]; r[y+'_se']=b[1]; r['n_large']=b[2]
    e=big(D,'tot',extra=True); r.update(pay=e[0][0],pay_se=e[0][1],prem=e[1][0],prem_se=e[1][1]); u=level(D,'tot',10,200); r.update(u=u[0],u_se=u[1]); return r
if __name__=='__main__':
    d=pd.read_pickle(C4+'december.pkl')[['t','sid','F','n','k','I','R','z','set','w','sg','J','mx','tot','new']]; print('N4 total: payment, premium',big(d,'tot',extra=True)); print('N4 basis: payment, premium',big(d,'J',extra=True)); print('N4 index: payment, premium',big(d,'mx',extra=True))
    D=load4(['b-1','b0','mall0']); D['J']=trim(D.b0-D['b-1']); D['mx']=D.mall0; D['tot']=D.J+D.mall0; D=D[D.new][['t','sid','F','n','k','I','R','z','set','w','sg','J','mx','tot','new']]; T1=int(pd.Timestamp('2026-12-01').value/3.6e12); W=[('Dec 1-22',d)]
    for i in range(1,21): a=T1-i*528; W.append((str(pd.Timestamp(a*3600,unit='s').date()),D[(D.t>=a)&(D.t<a+528)]))
    with ProcessPoolExecutor(4) as ex: R=pd.DataFrame(list(ex.map(run,W)))
    R.to_csv(ROOT+'/results/round4_g7_windows.csv',index=False); print(R.round(3).to_string()); h=R.iloc[1:]; print('share of earlier windows with kink below December',(h.kink<R.kink[0]).mean(),'mean',h.kink.mean(),'sd',h.kink.std(),'index slope mean',h.mx.mean(),'sd',h.mx.std())
    print('interval mix',d[d.set].n.value_counts(normalize=True).round(2).to_dict()); 
    H=ROOT+'/data/hourly_dec'; tot=0; 
    a=d[d.set&(d.z.abs()>5)]; fh=(a.R+np.clip(a.I-a.R,-5,5))*a.k; print('replication error of the formula, median and 95%',(a.F-fh).abs().quantile([.5,.95]).round(4).tolist())
