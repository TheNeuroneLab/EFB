"""G7. The seven predictions of DESIGN_4.md on 1-22 December 2026. usage: 59_fresh.py build | test
Correction after the first run: the N4 rows printed the payment coefficient instead of the premium coefficient (first output kept in results/round4_g7_first_run.csv)."""
import sys; from r4lib import *; from concurrent.futures import ProcessPoolExecutor
NEW=ROOT+'/data/december'; FND=ROOT+'/data/december_funding'; HR=ROOT+'/data/hourly_dec'
T0=int(pd.Timestamp('2026-11-30').value//10**6); DEC=int(pd.Timestamp('2026-12-01').value//10**6)//3600000; N=23*1440
def feat(s):
    """same features as month() in 01_extract.py, from daily files"""
    f=f'{FND}/{s}.npy'; h=f'{ROOT}/data/hourly/{s}.npy'
    if not(os.path.exists(f) and os.path.exists(h)): return s,'no funding or no November file'
    f=np.load(f)
    if len(f)<2: return s,'no payments'
    z=np.load(f'{NEW}/{s}.npz')
    def grid(a): o=np.full((N,a.shape[1]-1),np.nan); j=((a[:,0]-T0)//60000).astype(int); g=(j>=0)&(j<N); o[j[g]]=a[g,1:]; return o
    p,k,i=(grid(z[c]) for c in('premiumIndexKlines','klines','indexPriceKlines')); p=p[:,0]*1e4
    with np.errstate(all='ignore'): b=np.log(k[:,1]/i[:,1])*1e4; bo=np.log(k[:,0]/i[:,0])*1e4; x=np.log(i[:,1])*1e4
    vol,tb=k[:,2],k[:,3]; H=np.arange(0,N,60); R=np.full((len(H),len(COLS)),np.nan); R[:,0]=T0/3.6e6+np.arange(len(H))
    j=np.rint((f[:,0]-T0)/3.6e6).astype(int); g=(j>=0)&(j<len(H)); n=np.diff(j).astype(float); n=np.r_[n[0],n]; R[j[g],1]=f[g,1]*1e4; R[j[g],2]=n[g]   # interval: hours since the previous payment
    c=3; cs=np.concatenate([[0],np.cumsum(p)]) if not np.isnan(p).any() else None
    for h_ in(1,4,8):
        L=60*h_; w=np.arange(1,L+1)/(L*(L+1)/2); q=H>=L; R[q,c]=p[H[q][:,None]+np.arange(-L,0)]@w; c+=1
    def at(a,o): ix=H+o; r=np.full(len(H),np.nan); g=(ix>=0)&(ix<N); r[g]=a[ix[g]]; return r
    for a in(b,p):
        for o in OFF: R[:,c]=at(a,o); c+=1
    x1=at(x,-1)
    for o in OFF: R[:,c]=at(x,o)-x1; c+=1
    R[:,c]=bo[H]; c+=1
    for a in(vol,tb):
        for o in VM: R[:,c]=at(a,o); c+=1
    for a in(vol,tb): C=np.concatenate([[0],np.nancumsum(a)]); r=np.full(len(H),np.nan); g=H>=60; r[g]=(C[H[g]-10]-C[H[g]-60])/50; R[:,c]=r; c+=1
    for h_ in(1,4,8):
        L=60*h_; g=H>=L
        if cs is not None: R[g,c]=(cs[H[g]]-cs[H[g]-L])/L
        c+=1
    assert c==len(COLS); old=np.load(h); old=old[(old[:,0]>=DEC-720)&(old[:,0]<DEC)]
    # check on 30 November, which both sources cover
    ov=R[(R[:,0]<DEC)]; m=pd.DataFrame(old).merge(pd.DataFrame(ov),on=0,suffixes=('a','b')); chk=np.nanmax(np.abs(m[f"{CI['b0']}a"]-m[f"{CI['b0']}b"])) if len(m) and m[f"{CI['b0']}a"].notna().any() else np.nan
    np.save(f'{HR}/{s}.npy',np.r_[old,R[R[:,0]>=DEC]].astype(np.float32)); return s,float(chk)
if __name__=='__main__' and sys.argv[1]=='build':
    os.makedirs(HR,exist_ok=True); S=sorted(f[:-4] for f in os.listdir(NEW) if f.endswith('.npz'))
    with ProcessPoolExecutor(4) as ex: r=list(ex.map(feat,S,chunksize=8))
    bad=[x for x in r if isinstance(x[1],str)]; c=np.array([x[1] for x in r if not isinstance(x[1],str)]); print(len(S),'contracts with archives; left out',len(bad),bad[:8],'; largest difference with the monthly files on 30 November',np.nanmax(c),'missing check',np.isnan(c).sum())
elif __name__=='__main__':
    import lib; S=sorted(f[:-4] for f in os.listdir(HR)); ix=['t','F','n','P1','P4','P8','Q1','b-1','vbase','b-2','b-3','b0','x0']; out=[]
    for j,s in enumerate(S): a=np.load(f'{HR}/{s}.npy')[:,[CI[c] for c in ix]]; out.append(np.c_[a,np.full(len(a),j)])
    D=pd.DataFrame(np.concatenate(out).astype(np.float64),columns=ix+['sid']); D['sid']=D.sid.astype(int); D['set']=D.F.notna(); D['n']=D.groupby('sid').n.transform(lambda x:x.bfill(limit=8)); D=D[D.n.isin([1,4,8])&(D.vbase>0)&D['b-1'].notna()&(D['b-1'].abs()<1000)].copy()
    n=D.n.values; D['new']=True; D['R']=np.where(n==8,D.P8,np.where(n==4,D.P4,D.Q1)); D['k']=np.where(n==8,1.,n/8); D['I']=1.; D=finalize(D); D=D[D.t>=DEC]; D['z']=D.R-D.I; D['F']=D.F.astype(float)
    D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx; D.to_pickle(ROOT+'/data/panel/r4/december.pkl')
    s=D[D.set]; print('contracts',D.sid.nunique(),'settlements',len(s),'control hours',int((~D.set).sum()),'last hour',dstr(D.t.max()) if False else pd.Timestamp(D.t.max()*3600,unit='s'),'beyond the edge',int((s.z.abs()>5).sum()),'z beyond 20',int((s.z.abs()>20).sum()),'payments 10-200',int(((s.F.abs()>10)&(s.F.abs()<=200)).sum()))
    o=Out('g7'); Es,Ec=edge_frame(D[D.set],'J',10),edge_frame(D[~D.set],'J',10); o.add(kink(Es),N='-',what='kink, settlement'); o.add(kink(Ec),N='-',what='kink, control hours'); o.add(dkink(Es,Ec),N='N1',what='kink difference')
    b=big(D,'tot'); o.add(b,N='N2',what='total slope, large payments'); print('N3: 95% interval',b[0]-1.96*b[1],b[0]+1.96*b[1])
    o.add(big(D,'tot',extra=True)[1],N='N4',what='premium given the payment, total'); o.add(big(D,'J',extra=True)[1],N='N4',what='premium given the payment, basis')
    o.add(level(D,'tot',10,200),N='N5',what='u, payments 10-200 bp'); 
    p=D.F.abs(); q=D[D.set&(p>10)&(p<=200)&D.tot.notna()]; d=np.clip(D.z.abs().values-5,0,None); C=D[~D.set&(D.z.abs()>5)&D.tot.notna()]; v=(q.tot*np.sign(q.F)).values.copy()
    for sg in(1,-1):
        c=C[np.sign(C.z)==sg]; dd=c.z.abs().values-5; X=np.c_[np.ones(len(c)),dd]; W=np.sqrt(c.w.values)[:,None]; bb=np.linalg.lstsq(X*W,(c.tot*sg).values*W[:,0],rcond=None)[0]; i=(np.sign(q.z)==sg).values&(q.z.abs()>5).values; v[i]-=bb[0]+bb[1]*(q.z.abs().values[i]-5)
    bb,V=ols_cl(np.c_[np.ones(len(q)),q.F.abs().values],q.F.abs().values-v,q.w.values,q.t.values.astype(np.int64),q.sid.values); o.add((bb[1],V[1,1]**.5,len(q)),N='N6',what='slope of u on the payment')
    o.add(big(D,'mx'),N='N7',what='spot index slope, large payments'); o.save()
