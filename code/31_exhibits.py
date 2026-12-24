"""Schematic of the payment rule and hours; model against untargeted moments. usage: 31_exhibits.py"""
from lib import *; G=ROOT+'/tex/gen/'; q=lambda f:pd.read_csv(f'{ROOT}/results/{f}.csv')
c=lambda b,s:(f'$-{abs(b):.3f}$' if round(b,3)<0 else f'{b:.3f}')+f' ({s:.3f})'; d=lambda v:f'$-{abs(v):.3f}$' if v<0 else f'{v:.3f}'
r=q('round2_reform_joint'); r=r[(r['sample']=='same contracts')&(r.y=='tot')].set_index(['lo','stat']); m=q('model_oos').set_index('stat').v; L=[]
for k,l,mk in(('4h before','Four-hour contracts, before','4h before'),('4h after','Four-hour contracts, after','4h after'),('4h ratio','\\quad ratio','4h ratio'),('8h before','Eight-hour contracts, before','8h before'),('8h after','Eight-hour contracts, after','8h after'),('8h ratio','\\quad ratio','8h ratio'),('diff-in-diff','Difference in differences','did')):
    L.append(f"{l} & {c(r.loc[(15,k)].est,r.loc[(15,k)].se)} & {d(m['model 15-195 '+mk])} & {c(r.loc[(0,k)].est,r.loc[(0,k)].se)} & {d(m['model 0-25 '+mk])} \\\\")
open(G+'tab_model.tex','w').write('\\begin{table}[htbp]\n\\centering\n\\caption{The formula change as predicted by the model.}\\label{tab:model}\n\\small\n\\begin{tabular}{@{}lrrrr@{}}\n\\toprule\n & \\multicolumn{2}{c}{15 to 195 bp beyond the edge} & \\multicolumn{2}{c}{0 to 25 bp beyond the edge} \\\\ \\cmidrule(lr){2-3}\\cmidrule(l){4-5}\n & Observed & Model & Observed & Model \\\\\n\\midrule\n'+'\n'.join(L)+'\n\\bottomrule\n\\end{tabular}\n\\par\\smallskip\\parbox{0.95\\linewidth}{\\footnotesize Response of the perpetual price per unit of premium. Observed values are those of Panel D of Table~\\ref{tab:separate} and the same regression closer to the edge, with standard errors in parentheses. Model values apply the regression to $R(F)$ from \\eqref{eq:closed} at the payment made in each settlement. The parameters are those estimated from the response by size, which pools all dates and intervals.}\n\\end{table}\n')
open(G+'fig_rule.tex','w').write(r'''\begin{figure}[htbp]
\centering
\begin{tikzpicture}
\begin{axis}[researchaxis,width=0.52\linewidth,height=6cm,title={(a) Payment and premium},xlabel={Centred premium $z$ (bp)},ylabel={Payment $F$ (bp)},xmin=-62,xmax=62,ymin=-46,ymax=46,xtick={-60,-30,-5,5,30,60},ytick={-40,-20,0,20,40},legend pos=north west]
\addplot[black!12,fill=black!8,draw=none,forget plot] coordinates {(-5,-46) (5,-46) (5,46) (-5,46)} \closedcycle;
\addplot[riskblue] coordinates {(-60,-39) (-44,-39) (-5,0) (5,0) (44,39) (60,39)};
\addlegendentry{$k=1$}
\addplot[riskred,dashed] coordinates {(-60,-27.5) (-5,0) (5,0) (60,27.5)};
\addlegendentry{$k=1/2$}
\node[font=\footnotesize,anchor=south] at (axis cs:52,39) {cap};
\end{axis}
\end{tikzpicture}\hfill
\begin{tikzpicture}[x=0.62cm,y=1cm,font=\footnotesize]
\node[font=\small] at (4,4.35) {(b) Hours of an eight-hour contract};
\draw[black!70,->] (-0.5,2.2) -- (8.8,2.2);
\foreach \h in {1,...,7} \draw[black!60,fill=white,line width=0.7pt] (\h,2.2) circle (2.4pt);
\foreach \h in {0,8} \fill[riskblue] (\h,2.2) circle (3pt);
\node[below] at (0,2.05) {$T-8$}; \node[below] at (4,2.05) {hours}; \node[below] at (8,2.05) {$T$};
\draw[black!60] (0.1,2.75) -- (0.1,2.9) -- (7.9,2.9) -- (7.9,2.75);
\node[above] at (4,2.9) {average premium $P$ known at $T$};
\fill[riskblue] (0.2,0.95) circle (3pt); \node[right] at (0.45,0.95) {settlement, payment $F(z)$};
\draw[black!60,fill=white,line width=0.7pt] (0.2,0.45) circle (2.4pt); \node[right] at (0.45,0.45) {control hour, same $z$, no payment};
\end{tikzpicture}
\caption{Sources of identification. Panel (a) shows the payment as a function of the premium for two values of the scale $k$, with the interest component set to zero. The shaded area is the dead zone. The level of the cap differs across contracts and is drawn for illustration. Panel (b) shows the hours at which one contract computes the same average premium with and without a payment.}\label{fig:rule}
\end{figure}
''')
print(open(G+'tab_model.tex').read())
