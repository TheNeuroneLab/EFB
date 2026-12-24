"""Specification-curve figure."""
from lib import *; K=pd.read_csv(ROOT+'/results/round3_speccurve_kink.csv'); L=pd.read_csv(ROOT+'/results/round3_speccurve_large.csv')
P=[('(a) Kink in the basis',K,'riskblue',(-.1,.55),0),('(b) Large payments, total',L[L.fam=='large'],'riskred',(-.1,1.35),1),('(c) Payment and premium jointly',None,None,(-.25,1.35),1)]
b='\\begin{groupplot}[researchaxis,group style={group size=3 by 1,horizontal sep=0.95cm},width=0.36\\linewidth,height=5.4cm,xlabel={Specification, ranked}]\n'
def cur(d,c): d=d.sort_values('est').reset_index(drop=True); x=range(1,len(d)+1); up=' '.join(f'({i},{v:.3f})' for i,v in zip(x,d.est+1.96*d.se)); lo=' '.join(f'({i},{v:.3f})' for i,v in list(zip(x,d.est-1.96*d.se))[::-1]); return f'\\addplot[draw=none,fill={c}!18,forget plot] coordinates {{{up} {lo}}} \\closedcycle;\n\\addplot[{c},no marks] coordinates {{{" ".join(f"({i},{v:.3f})" for i,v in zip(x,d.est))}}};\n'
for t,d,c,(a,z),one in P:
    n=len(d) if d is not None else (L.fam=='joint payment').sum(); b+=f'\\nextgroupplot[title={{{t}}},xmin=0,xmax={n+1},ymin={a},ymax={z}]\n'+''.join(f'\\addplot[black!45,densely dotted,thin,forget plot] coordinates {{(0,{y}) ({n+1},{y})}};\n' for y in((0,1) if one else (0,)))
    b+=cur(d,c) if d is not None else cur(L[L.fam=='joint payment'],'riskred')+cur(L[L.fam=='joint premium'],'black')
cap=f"Specification curves. Panel (a) shows {len(K)} estimates of the settlement-minus-control kink over weights, bandwidths of 5 to 20 bp, two inner bandwidths, two trimming rules, and the two samples. Panels (b) and (c) show {(L.fam=='large').sum()} estimates each of the response to large payments and of the coefficients on payment (upper) and premium (lower) in \\eqref{{eq:horse}}, over weights, lower limits of 10 to 25 bp, upper limits of 100 to 395 bp, trimming, and samples. Estimates are ranked within each series. Shaded areas are 95\\% intervals clustered by hour and contract."
open(ROOT+'/tex/gen/fig_spec.tex','w').write('\\begin{figure}[htbp]\n\\centering\n\\begin{tikzpicture}\n'+b+'\\end{groupplot}\n\\end{tikzpicture}\n\\caption{'+cap+'}\\label{fig:spec}\n\\end{figure}\n')
for k,g in pd.concat([K,L]).groupby('fam'): print(k,len(g),g.est.min().round(3),g.est.max().round(3),'median',g.est.median().round(3),'sig+',(g.t>1.96).sum(),'sig-',(g.t<-1.96).sum())
print(K[K.t<=1.96].round(3).to_string())
