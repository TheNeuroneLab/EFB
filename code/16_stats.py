import sys; from lib import *
I=json.load(open(ROOT+'/data/inventory.json')); T=('premiumIndexKlines','klines','indexPriceKlines'); out={}
for p in('disc','conf'):
    D=panel(p,['mshare','b0','b-1','vbase']); S=D[D.set]; el=sum(1 for s in I if split(s)==p and any(all(m in I[s][t] for t in T) for m in I[s]['fund'])); nt=0
    for s in symbols(p): nt+=int((~np.isnan(np.load(f'{ROOT}/data/hourly/{s}.npy',mmap_mode='r')[:,CI['F']])).sum())
    fh=(S.R+np.clip(S.I-S.R,-5,5))*S.k; e=(S.F-fh).abs(); g=lambda q:dict(settlements=int(q.sum()),contracts=int(S.sid[q].nunique()),med_err=float(e[q].median()),within=float((e[q]<.5).mean()),dead=float((S.z[q].abs()<=5).mean()),above=float((S.z[q]>5).mean()),below=float((S.z[q]<-5).mean()),meanF=float(S.F[q].mean()),sdF=float(S.F[q].std()))
    out[p]=dict(eligible=el,raw_settlements=nt,contracts=int(S.sid.nunique()),settlements=len(S),control=int((~D.set).sum()),first=str(dstr(S.t).min()),last=str(dstr(S.t).max()),out_err=float(e[S.z.abs()>5].median()),
      absF=[float(x) for x in S.F.abs().quantile([.5,.9,.99,.999])],large15=int((S.z.abs()>20).sum()),sg=[float(x) for x in S.sg.quantile([.1,.5,.9])],hours=int(S.t.nunique()),
      groups={'8h before':g((S.n==8)&~S.new),'8h after':g((S.n==8)&S.new),'4h before':g((S.n==4)&~S.new),'4h after':g((S.n==4)&S.new),'1h after':g((S.n==1)&S.new),'all':g(S.n>0)})
json.dump(out,open(ROOT+'/results/stats.json','w'),indent=1); print(json.dumps(out,indent=0))
