"""G5, G8, G9, G10, G13, G14. usage: 54_r4tests.py {caps|placebo|premise|start|oos|switch}"""
import sys; from r4lib import *; from scipy.optimize import nnls,minimize; job=sys.argv[1]; o=Out(job)
def base(extra=(),e='0',floor=.5):
    D=load4(['b-1','b'+e,'mall'+e,'mun'+e]+list(extra),floor); J=D['b'+e]-D['b-1']; D['J']=J.where(J.abs()<=300); D['tot']=D.J+D['mall'+e]; D['totu']=D.J+D['mun'+e]; return D
if job=='caps':
    D=base(); D=D[D.part=='conf']; z=D.z.abs()-5; q=(z>15)&(z<=195); D=D[q]; Fh=np.where(D.set,(D.R+np.clip(D.I-D.R,-5,5))*D.k,0.); sg=np.sign(D.z.values); D['cut']=np.where(D.set,(Fh-np.nan_to_num(D.F))*sg,0.); D.loc[D.cut.abs()<.5,'cut']=0.; c=D[D.set&(D.cut>1)]; print('capped settlements',len(c),'contracts',c.sid.nunique(),'days',(c.t//24).nunique(),'settlement hours',c.t.nunique(),'top contract share',(c.sid.value_counts().iloc[:5]/len(c)).round(3).tolist(),'top day share',((c.t//24).value_counts().iloc[:5]/len(c)).round(3).tolist(),'years',dstr(c.t).dt.year.value_counts().to_dict())
    def reg(g,cl='hour',y='tot'):
        g=g[g[y].notna()]; s=np.sign(g.z.values); z=np.abs(g.z.values)-5.; e=(s>0)*1.; S=g.set.values*1.; X=np.c_[e,1-e,e*z,(1-e)*z,e*S,(1-e)*S,np.where(S>0,np.nan_to_num(g.F.values)*s,0),g.cut.values].astype(float); t=g.t.values.astype(np.int64)//(24 if cl=='day' else 1); b,V=ols_cl(X,g[y].values.astype(float)*s,g.w.values.astype(float),t,g.sid.values); return (b[-1],V[-1,-1]**.5,int((g.cut>1).sum())),(b[-2],V[-2,-2]**.5,int(S.sum()))
    top=c.sid.value_counts().index; td=(c.t//24).value_counts().index
    for l,g,cl in(('baseline',D,'hour'),('day clusters',D,'day'),('without largest contract',D[D.sid!=top[0]],'day'),('without five largest contracts',D[~D.sid.isin(top[:5])],'day'),('without five largest days',D[~(D.t//24).isin(td[:5])],'day')):
        a,b=reg(g,cl); o.add(a,spec=l,stat='removed'); o.add(b,spec=l,stat='payment')
    a,b=reg(D,'day','totu'); o.add(a,spec='untreated benchmark',stat='removed'); o.add(b,spec='untreated benchmark',stat='payment'); o.save()
if job=='placebo':
    D=base(floor=2.); m=(dstr(D.t).dt.year*12+dstr(D.t).dt.month-1).values; D['m']=m; D=D[D.n.isin([4,8])]
    def raw(g,lo,hi): return big(g,'tot',lo,hi,raw=True)
    m0=2025*12+8
    for b in range(-9,8):                                       # two-month event bins; bin 0 starts at the change
        a=T_NEW+b*61*24; g=D[(D.t>=a)&(D.t<a+61*24)]
        for n in(4,8):
            h=g[g.n==n]
            if h.set.sum()>200:
                try: o.add(raw(h,5,195),kind='path',bin=b,n4=n)
                except Exception: pass
    def did(g,T0,w,lo,hi):                                       # stacked difference in differences, contracts seen on both sides
        g=g[(g.t>=T0-w*24)&(g.t<T0+w*24)]; g=g.assign(post=g.t>=T0); c=g[g.set].groupby(['sid','n']).post.nunique(); c=set(c[c==2].index); g=g[[x in c for x in zip(g.sid,g.n)]]; q=(g.z.abs()-5>lo)&(g.z.abs()-5<=hi)&g.tot.notna(); g=g[q]; s=np.sign(g.z.values); z=np.abs(g.z.values)-5.; X=[]
        for n in(4,8):
            for p in(0,1):
                c=((g.n.values==n)&(g.post.values==p))*1.; e=(s>0)*1.; S=g.set.values*1.; X+=[c*e,c*(1-e),c*e*z,c*(1-e)*z,c*e*S,c*(1-e)*S,c*S*z]
        X=np.c_[tuple(X)].astype(float); k=np.abs(X).sum(0)>0; b,V=ols_cl(X[:,k],g.tot.values.astype(float)*s,g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); L=np.zeros(28); L[6],L[13],L[20],L[27]=-1,1,1,-1; L4=np.zeros(28); L4[6],L4[13]=-1,1; L8=np.zeros(28); L8[20],L8[27]=-1,1
        return [(float(l[k]@b),float(l[k]@V@l[k])**.5,int(g.set.sum())) for l in(L,L4,L8)]
    for w in(180,270):
        for lo,hi in((0,25),(5,195),(15,195)):
            for off in(0,-180,-270,-360,-450,-540):
                if off and -off<w: continue
                try:
                    for l,b in zip(('did','4h change','8h change'),did(D,T_NEW+off*24,w,lo,hi)): o.add(b,kind=l,bin=off,window=w,lo=lo,hi=hi)
                except Exception as x: print('skip',w,lo,off,x)
    o.save()
if job=='premise':
    D=base(('v-1','v0','b-11','x' if False else 'raw-11','raw0','vbase')); D=D[(D.z.abs()<=25)]
    D['absJpre']=(D['b-1']-D['b-11']).abs().clip(upper=300); D['absX']=D.raw0.abs().clip(upper=300); D['absXpre']=D['raw-11'].abs().clip(upper=300); D['volpre']=(D['v-1']/D.vbase.where(D.vbase>0)).clip(0,50); D['volpost']=(D.v0/D.vbase.where(D.vbase>0)).clip(0,50)
    for p in('conf','disc'):
        for y in('absJpre','absXpre','volpre','volpost','absX'):
            E=edge_frame(D[D.part==p],y,10); E['y']*=E.edge; E['k']=1.; m=np.average(E.y[E['set']],weights=E.w[E['set']]); b=dkink(E[E['set']],E[~E['set']]); o.add(b,part=p,outcome=y,mean=m,rel=b[0]/m)
    o.save()
if job=='start':                                                 # threshold estimator on settlements simulated from the cost models, true edge at 5 bp
    D=base(); D=D[(D.part=='conf')&(D.z.abs()<=25)&D.J.notna()]; M=json.load(open(ROOT+'/results/model_conf.json')); sl=pd.read_csv(ROOT+'/results/round3_cost_slopes.csv'); K=sl.F.values; Ks=np.r_[K[1:],200.]; s0=sl.slope.values
    S=D[D.set]; z=S.z.values.astype(float); w=S.w.values.astype(float); F=np.sign(z)*np.clip(np.abs(z)-5,0,None)*S.k.values+S.I.values*S.k.values; kb=S.k.values; aF=np.abs(F)
    uni=lambda p:p-(np.sqrt((1+M['A'])**2+2*M['C']*p)-(1+M['A']))/M['C']; gen=lambda p:p-np.minimum(np.maximum(p[:,None]-K,0),Ks-K)@s0; prop=lambda p:.55*p
    C=D[~D.set]; pool=C.J.values.astype(float); zc=C.z.values; wc=C.w.values.astype(float); rng=np.random.default_rng(4); grid=np.arange(3,9.01,.5); zb=np.round(z*4)/4
    P=np.c_[tuple([np.ones(len(z)),z/25,(z/25)**2,(z/25)**3,np.abs(z)/25])]
    for nm,f in(('uniform costs',uni),('general costs',gen),('proportional',prop)):
        mu=np.sign(F)*f(aF)*(1-M['rho'] if nm!='proportional' else .5); T=[]
        XS=[np.c_[P,kb*np.sign(z)*np.clip(np.abs(z)-t,0,None)] for t in grid] if nm=='uniform costs' else XS; AI=[np.linalg.inv(X.T@(X*w[:,None])) for X in XS] if nm=='uniform costs' else AI
        def fit(y): c=[X.T@(w*y) for X in XS]; return grid[int(np.argmax([v@A@v for v,A in zip(c,AI)]))]
        T0=fit(mu)
        for r in range(20):
            ix=rng.integers(0,len(pool),len(z)); T.append(fit(mu+pool[ix]*np.sqrt(wc[ix]/w)))
        o.add((T0,0.,1),model=nm+', no noise',lo=T0,hi=T0)
        o.add((np.mean(T),np.std(T),len(T)),model=nm,lo=np.min(T),hi=np.max(T))
    o.save()

if job=='oos':                                                   # functions of the payment fitted before 18 Sep 2025, compared afterwards
    from scipy.optimize import least_squares
    for bench in('mall','mun'):
        D=load4(['b-1','b0',bench+'0']); J=D.b0-D['b-1']; D['y']=J.where(J.abs()<=300)+D[bench+'0']; D=D[D.y.notna()]; sg=np.sign(np.where(D.set,np.nan_to_num(D.F),D.z)); D['v']=D.y*sg; D['d']=np.clip(D.z.abs()-5,0,None); D['p']=np.nan_to_num(D.F.abs()); D['v']=D.v.astype(float)
        for new in(False,True):
            for s in(1,-1):
                q=((np.sign(D.z)==s)&(D.d>0)&(D.new==new)).values; c=q&~D.set.values; X=np.c_[np.ones(c.sum()),D.d.values[c]]; W=np.sqrt(D.w.values[c])[:,None]; b=np.linalg.lstsq(X*W,D.v.values[c]*W[:,0],rcond=None)[0]; i=q&D.set.values; v=D.v.values.copy(); v[i]-=b[0]+b[1]*D.d.values[i]; D['v']=v
        S=D[D.set&(D.p>.05)&(D.p<=200)&D.n.isin([4,8])]; tr=S[~S.new]; te=S[S.new]
        E=np.exp(np.linspace(np.log(.05),np.log(200),61)); g=np.clip(np.digitize(tr.p,E)-1,0,59); w=tr.w.values.astype(float); W=np.bincount(g,w,60); ok=W>0; P=np.bincount(g,w*tr.p,60)[ok]/W[ok]; Y=np.bincount(g,w*tr.v,60)[ok]/W[ok]; cnt=np.bincount(g,minlength=60)[ok]; V=np.bincount(g,(w*(tr.v.values-0))**2,60)[ok]/W[ok]**2; e=np.sqrt(V)
        K=np.array([.6,1.05,2,3.5,6,10,16,25,40,70,120,200.]); B=lambda p:np.minimum(np.asarray(p,float)[:,None],K); a=nnls(np.c_[B(P)]/e[:,None],(P-Y).clip(None,None)/e)[0]
        F={'proportional':((lambda p,c:c[0]*p),[.5]),'uniform costs':((lambda p,c:p-(np.sqrt((1+abs(c[0]))**2+2*abs(c[1])*p)-(1+abs(c[0])))/max(abs(c[1]),1e-6)),[.5,.7]),
           'equal costs':((lambda p,c:np.where(p<=(1+abs(c[0]))*abs(c[1]),abs(c[0])/(1+abs(c[0]))*p,p-abs(c[1]))),[.5,5.]),
           'inattention, quadratic':((lambda p,c:p*(abs(c[0])+(1-abs(c[0]))*np.clip(1-(abs(c[1])/p)**2,0,None))),[.3,5.]),'inattention, logit':((lambda p,c:p*(abs(c[0])+(1-abs(c[0]))*(1/(1+np.exp(-(p-abs(c[1]))/max(abs(c[2]),.1)))))),[.3,8.,3.]),'full pricing':((lambda p,c:p),[])}
        pr={'general costs':te.p.values-B(te.p.values)@a}; pin={'general costs':P-B(P)@a}; par={'general costs':a.round(3).tolist()}
        for k,(f,c0) in F.items():
            c=least_squares(lambda c:(Y-f(P,c))/e,c0).x if c0 else []; pr[k]=f(te.p.values.astype(float),c); pin[k]=f(P,c); par[k]=np.round(np.abs(c),3).tolist()
        t,h=te.t.values.astype(np.int64),te.sid.values; y=te.v.values; wt=te.w.values.astype(float); L0=wt*(y-pr['general costs'])**2; sst=(wt*y**2).sum(); big_=te.p.values>5
        for k in pr:
            L=wt*(y-pr[k])**2; dd=(L-L0)/wt.mean(); b,Vv=ols_cl(np.ones((len(dd),1)),dd,np.ones(len(dd)),t,h) if k!='general costs' else ([0.],np.array([[1.]])); b2,V2=ols_cl(pr[k][big_][:,None],y[big_],wt[big_],t[big_],h[big_]); m=lambda lo,hi:((te.p>lo)&(te.p<=hi)).values
            o.add((b[0],Vv[0,0]**.5,len(te)),bench=bench,model=k,r2=1-L.sum()/sst,insample=(((Y-pin[k])/e)**2).sum(),slope=b2[0],slope_se=V2[0,0]**.5,**{f'u{lo}-{hi}':np.average(te.p[m(lo,hi)]-pr[k][m(lo,hi)],weights=wt[m(lo,hi)]) for lo,hi in((1,5),(5,10),(10,25),(25,70),(70,200))},par=str(par[k]))
        print(bench,'observed after the change',{f'{lo}-{hi}':round(np.average((te.p-te.v)[(te.p>lo)&(te.p<=hi)],weights=wt[((te.p>lo)&(te.p<=hi)).values]),2) for lo,hi in((1,5),(5,10),(10,25),(25,70),(70,200))},'train',len(tr))
        # regression coefficients implied after the change, near the edge and beyond, four-hour contracts
        q4=(te.n==4).values
        for lo,hi in((0,25),(15,195)):
            q=q4&(te.d>lo).values&(te.d<=hi).values; e1=(te.z.values>0)[q]*1.; fs=(np.sign(te.F.values)*np.sign(te.z.values))[q]; zz=te.d.values[q].astype(float); wq=wt[q]
            def sl(v): b,V=ols_cl(np.c_[e1,1-e1,zz],v*fs,wq,t[q],h[q]); return b[-1],V[-1,-1]**.5
            print(bench,lo,hi,'observed slope',np.round(sl(y[q]),3),{k:round(sl(pr[k][q])[0],3) for k in pr})
    o.save()
if job=='switch':
    D=base(('vbase',),floor=2.); D=D[D.z.abs()<=200]; D=D.sort_values(['sid','t']).reset_index(drop=True); D['h']=D.t%8
    def slope(g,lo=5,hi=195,k=None):
        g=g[(g.z.abs()-5>lo)&(g.z.abs()-5<=hi)&g.tot.notna()]; s=np.sign(g.z.values); z=np.abs(g.z.values)-5.; e=(s>0)*1.; kk=g.k.values if k is None else k; b,V=ols_cl(np.c_[e,1-e,kk*z].astype(float),g.tot.values.astype(float)*s,g.w.values.astype(float),g.t.values.astype(np.int64),g.sid.values); return b[-1],V[-1,-1]**.5,len(g)
    st=D[D.set]; prev=st.groupby('sid').n.shift(); ch=st[prev.notna()&(prev!=st.n)].assign(p=prev)
    # (a) eight to four hours, with contracts that stayed at eight hours, same calendar hours and volume quintile
    s8=st[st.n==8].groupby('sid').t.agg(['min','max']); a4=st[(st.h==4)&(st.n==4)].groupby('sid').t.min(); sw={k:v for k,v in a4.items() if k in s8.index and s8['min'][k]<v-1440}
    e=D.t-D.sid.map(sw); T=D[e.notna()&(e.abs()<=4380)].assign(e=e); T=T[((T.e<0)&(T.n==8))|((T.e>=0)&(T.n==4))]
    for l,H in(('new hours',T.h==4),('old hours',T.h==0)):
        for per,q in(('before',T.e<0),('after',T.e>=0)): o.add(slope(T[H&q],k=1.),test='8h to 4h',group='switchers',hours=l,period=per)
    vq=D.groupby('sid').vbase.median(); C=D[(D.n==8)&~D.sid.isin(sw)]; sv=np.log(vq[list(sw)].clip(lower=1)); cv=np.log(vq[C.sid.unique()].clip(lower=1)); acc={('new hours','before'):[],('new hours','after'):[],('old hours','before'):[],('old hours','after'):[]}
    C=C[(C.z.abs()>10)&C.h.isin([0,4])]; gs={k:g for k,g in C.groupby('sid')}
    for k,v in sw.items():                                       # ten nearest contracts by volume that stayed at eight hours over the same dates
        n=0
        for c in (cv-sv[k]).abs().sort_values().index:
            g=gs.get(c)
            if g is None: continue
            x=g[(g.t>=v-4380)&(g.t<v+4380)]
            if (x.t<v).sum()<1 or (x.t>=v).sum()<1: continue
            for l,hh in(('new hours',4),('old hours',0)): y=x[x.h==hh]; acc[l,'before'].append(y[y.t<v]); acc[l,'after'].append(y[y.t>=v])
            n+=1
            if n==10: break
    for (l,per),g in acc.items(): g=pd.concat(g).drop_duplicates(['sid','t']); o.add(slope(g,k=1.),test='8h to 4h',group='matched, stayed at 8h',hours=l,period=per)
    # (b) changes between one and four hours: at hours not divisible by four the contract pays only while hourly
    for p,n,lab in((1,4,'1h to 4h'),(4,1,'4h to 1h')):
        ev=ch[(ch.p==p)&(ch.n==n)][['sid','t']]; 
        for days in(7,30):
            A={('odd','before'):[],('odd','after'):[],('common','before'):[],('common','after'):[]}
            for s,t in ev.itertuples(index=False):
                g=D[(D.sid==s)]; g=g[(g.t>=t-24*days)&(g.t<=t+24*days)]; b=g[(g.t<t-(n-1 if n==4 else 0))&(g.n==p)]; a=g[(g.t>=t)&(g.n==n)]
                for per,x in(('before',b),('after',a)): A['odd',per].append(x[x.t%4!=0]); A['common',per].append(x[x.t%4==0])
            for (hh,per),g in A.items():
                g=pd.concat(g).drop_duplicates(['sid','t']); 
                if hh=='odd': g=g[g.set==((per=='before')==(p==1))]
                o.add(slope(g,k=.125 if hh=='odd' else None),test=f'{lab}, {days} days',group='switchers',hours='paid only while hourly' if hh=='odd' else 'paid throughout',period=per)
    o.save()
