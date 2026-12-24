"""G11, G12 (and G2 under clean benchmarks). usage: 53_bench.py {slopes|levels|stable}"""
import sys; from r4lib import *; job=sys.argv[1]; o=Out('bench_'+job); M=('raw','mall','mun','mloo','mbtc')
if job=='slopes':
    D=load4(['b-1','b0','b1','b4']+[m+e for m in M for e in('0','1','4')])
    for e in('0','1','4'):
        J=D['b'+e]-D['b-1']; J=J.where(J.abs()<=300)
        for m in M:
            D['x']=D[m+e]; D['y']=J+D.x
            for y,l in(('x','index'),('y','total')):
                o.add(big(D,y),end=e,bench=m,stat=l)
if job=='levels':
    D=load4(['b-1','b0','b1','b4','b59']+[m+e for m in M for e in('0','1','4','59')])
    for e in('0','1','4','59'):
        J=D['b'+e]-D['b-1']; J=J.where(J.abs()<=300)
        for m in M:
            D['y']=J+D[m+e]
            for lo,hi in((2.5,5),(5,10),(10,25),(25,70),(70,200),(10,200)): o.add(level(D,'y',lo,hi),end=e,bench=m,lo=lo,hi=hi)
if job=='stable':
    S={p:symbols(p) for p in('conf','disc')}; ST={'USDC','BUSD','TUSD','FDUSD','USDP','DAI','USDE','USD1','PYUSD','XUSD','BFUSD','EUR','EURI','AEUR','PAXG','XAUT'}; st=[i+100000*(p=='disc') for p in S for i,s in enumerate(S[p]) if re.sub('(USDT|USDC|BUSD)$','',s) in ST]; print('pairs dropped',[S['disc'][i-100000] if i>=100000 else S['conf'][i] for i in st])
    D=load4(['b-1','b0','mall0','mun0']); J=D.b0-D['b-1']; D['J']=J.where(J.abs()<=300); D['tot']=D.J+D.mall0; D['totu']=D.J+D.mun0; D=D[~D.sid.isin(st)]
    for p in('conf','disc'):
        for fl in(.5,2):
            g=D[D.part==p].copy(); g['w']=1/np.clip(g.sg,fl,None)**2; k=g[g.z.abs()<=25]
            for y in('J','tot','totu'):
                E=edge_frame(k,y,10); a,b=E[E['set']],E[~E['set']]; o.add(kink(a),part=p,floor=fl,stat='kink '+y); o.add(kink(b),part=p,floor=fl,stat='control kink '+y); o.add(dkink(a,b),part=p,floor=fl,stat='difference '+y); o.add(big(g,y),part=p,floor=fl,stat='large '+y)
o.save()
