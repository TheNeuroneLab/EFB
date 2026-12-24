"""Write TikZ figure files from result CSVs. usage: 13_figures.py part"""
import sys; from lib import *
part=sys.argv[1]; G=ROOT+'/tex/gen/'; r=lambda j:pd.read_csv(f'{ROOT}/results/sec_{part}_{j}.csv')
def pts(x,y,e=None): return ' '.join(f'({a:g},{b:.3f})'+(f' +- (0,{c:.3f})' if e is not None else '') for a,b,c in zip(x,y,(1.96*np.asarray(e) if e is not None else [0]*len(x))))
def w(n,s): open(G+n+'.tex','w').write(s)
EB='error bars/.cd,y dir=both,y explicit,error bar style={line width=0.4pt},error mark options={line width=0.4pt,mark size=1.2pt,rotate=90}'
def fig(body,cap,lab): return '\\begin{figure}[htbp]\n\\centering\n\\begin{tikzpicture}\n'+body+'\n\\end{tikzpicture}\n\\caption{'+cap+'}\\label{'+lab+'}\n\\end{figure}\n'
caps=json.load(open(ROOT+'/tex/captions.json')) if os.path.exists(ROOT+'/tex/captions.json') else {}
C=lambda k:caps.get(k,k)
# 1 shape
s=r('shape'); S,K=[s[s['sample']==q].sort_values('z') for q in('set','ctl')]; m=pd.read_csv(f'{ROOT}/results/model_{part}.csv').sort_values('z')
n=lambda d:d[d.z.abs()<=20]; f=lambda d:d[d.z.abs()<=200]
def panel_shape(v,ttl,yl,leg,q,xm,ym,yt,xt):
    a,b=q(S),q(K); mm=q(m); 
    return f'''\\nextgroupplot[title={{{ttl}}},ylabel={{{yl}}},xmin=-{xm},xmax={xm},ymin=-{ym},ymax={ym},xtick={{{xt}}},ytick={{{yt}}}{",legend pos=north west" if leg else ""}]
\\addplot[black!45,densely dotted,thin,forget plot] coordinates {{(-5,-{ym}) (-5,{ym})}};
\\addplot[black!45,densely dotted,thin,forget plot] coordinates {{(5,-{ym}) (5,{ym})}};
\\addplot[black!55,mark=o,mark size=1.1pt,line width=0.5pt] coordinates {{{pts(b.z.round(2),b[v])}}};
{chr(92)+"addlegendentry{Hours without payment}" if leg else ""}
\\addplot[riskblue,only marks,mark=*,mark size=1.3pt,{EB}] coordinates {{{pts(a.z.round(2),a[v],a[v+"_se"])}}};
{chr(92)+"addlegendentry{Settlement hours}" if leg else ""}
\\addplot[riskred,no marks] coordinates {{{pts(mm.z.round(2),mm[v+"_fit"])}}};
{chr(92)+"addlegendentry{Model}" if leg else ""}
'''
w('fig_shape',fig('\\begin{groupplot}[researchaxis,group style={group size=2 by 2,horizontal sep=1.5cm,vertical sep=1.75cm},width=0.5\\linewidth,height=5.4cm,xlabel={Centred premium $z$ (bp)}]\n'
 +panel_shape('J','(a) Basis, near the edges','Change over settlement (bp)',True,n,20,7,'-6,-3,0,3,6','-15,-5,5,15')+panel_shape('mx','(b) Spot index, near the edges','',False,n,20,7,'-6,-3,0,3,6','-15,-5,5,15')
 +panel_shape('J','(c) Basis, full range','Change over settlement (bp)',False,f,160,50,'-40,-20,0,20,40','-150,-75,0,75,150')+panel_shape('mx','(d) Spot index, full range','',False,f,160,50,'-40,-20,0,20,40','-150,-75,0,75,150')
 +'\\end{groupplot}',C('shape'),'fig:shape'))
# 2 false-edge scan
d=r('false'); d=d[d.v.abs()<=10]; a,b=[d[d['sample']==q] for q in('set','ctl')]
ax=lambda ttl,leg,x:f'''\\nextgroupplot[title={{{ttl}}},{"ylabel={Estimated kink}," if leg else ""}xmin=-10.5,xmax=10.5,ymin=-1.05,ymax=1.05,xtick={{-10,-5,0,5,10}},ytick={{-1,-0.5,0,0.5,1}}]
\\addplot[black!45,densely dotted,thin,forget plot] coordinates {{(-5,-1.05) (-5,1.05)}};
\\addplot[black!45,densely dotted,thin,forget plot] coordinates {{(5,-1.05) (5,1.05)}};
\\addplot[{'riskblue' if leg else 'black!60'},mark=*,mark size=1.1pt,{EB}] coordinates {{{pts(x.v,x.est,x.se)}}};
'''
w('fig_scan',fig('\\begin{groupplot}[researchaxis,group style={group size=2 by 1,horizontal sep=1.2cm},width=0.5\\linewidth,height=5.2cm,xlabel={Assumed edge (bp)}]\n'+ax('(a) Settlement hours',True,a)+ax('(b) Hours without payment',False,b)+'\\end{groupplot}',C('scan'),'fig:scan'))
# 2b threshold profile
o=''
for q,st,l in(('conf','riskblue,mark=*,mark size=1.4pt','Confirmation'),('disc','riskred,mark=square*,mark size=1.3pt','Discovery'),('bybit','black!60,mark=triangle*,mark size=1.6pt','Bybit')):
    y=json.load(open(f'{ROOT}/results/threshold_{q}.json'))['J threshold']['profile']; y=np.array(y); o+=f'\\addplot[{st}] coordinates {{{pts(y[:,0],y[:,1]/y[:,1].max())}}};\n\\addlegendentry{{{l}}}\n'
w('fig_threshold',fig('\\begin{axis}[researchaxis,width=0.8\\linewidth,height=5.6cm,xmin=-0.3,xmax=12.8,ymin=-0.04,ymax=1.08,xtick={0,2,4,5,6,8,10,12},xlabel={Assumed start of the response, distance from the centre (bp)},ylabel={Loss of fit (share of maximum)},legend style={at={(0.62,0.97)},anchor=north west}]\n\\addplot[black!45,densely dotted,thin,forget plot] coordinates {(5,-0.04) (5,1.08)};\n'+o+'\\end{axis}',C('threshold'),'fig:threshold'))
# 3 event-time path
p=r('path'); q1,q0=[p[p['sample']==q] for q in('set','ctl')]; T=r('pathT'); tt=lambda o:np.sign(o+.5)*np.log2(1+np.abs(np.where(o<0,o+1,o+1)))
tk=[-60,-16,-6,-2,-1,0,4,14,59]; 
xt=','.join(f'{x:.3f}' for x in tt(np.array(tk))); xl=','.join(f'${o+1}$' for o in tk)
ins=lambda x:pd.concat([x,pd.DataFrame(dict(v=[-1],est=[0.],se=[0.]))]).sort_values('v')
def P(x,st,l): x=ins(x); return f'\\addplot[{st},{EB}] coordinates {{{pts(tt(x.v.values).round(3),x.est,x.se)}}};\n'+(f'\\addlegendentry{{{l}}}\n' if l else '')
w('fig_path',fig(f'''\\begin{{groupplot}}[researchaxis,group style={{group size=2 by 1,horizontal sep=1.3cm}},width=0.5\\linewidth,height=5.6cm,xlabel={{Minutes from settlement}},xtick={{{xt}}},xticklabels={{{xl}}},xmin=-6.3,xmax=6.3,legend style={{at={{(0.03,0.97)}},anchor=north west}}]
\\nextgroupplot[title={{(a) At the edge}},ylabel={{Response per unit of funding}},ymin=-0.35,ymax=0.75]
'''+P(q1,'riskblue,mark=*,mark size=1.2pt','Settlement hours')+P(q0,'black!55,mark=o,mark size=1.2pt','Hours without payment')
+'\\nextgroupplot[title={(b) Payments beyond 15 bp},ymin=-0.45,ymax=1.6]\n'+P(T[T.test=='large path total'],'riskred,mark=square*,mark size=1.2pt','Perpetual price')+P(T[T.test=='large path index'],'riskblue,mark=*,mark size=1.2pt','Spot index')
+'\\addplot[black!45,densely dotted,thin,forget plot] coordinates {(-6.3,1) (6.3,1)};\n\\end{groupplot}',C('path'),'fig:path'))
# 4 size profile
z=r('size'); labs=['0--3','3--7','7--15','15--30','30--60','60--195']; B=lambda t,o:(np.arange(6)+o,z[z.test==t].est.values,z[z.test==t].se.values)
w('fig_size',fig(f'''\\begin{{axis}}[researchaxis,width=0.86\\linewidth,height=6cm,xmin=-0.5,xmax=5.5,ymin=-0.3,ymax=1.5,xtick={{0,...,5}},xticklabels={{{",".join(labs)}}},xlabel={{Distance beyond the edge (bp)}},ylabel={{Response per unit of funding}},legend style={{at={{(0.02,0.98)}},anchor=north west}}]
\\addplot[black!45,densely dotted,thin,forget plot] coordinates {{(-0.5,1) (5.5,1)}};
\\addplot[riskred,mark=square*,mark size=1.6pt,{EB}] coordinates {{{pts(*B('size tot',0))}}};
\\addlegendentry{{Perpetual price}}
\\addplot[riskblue,mark=*,mark size=1.6pt,{EB}] coordinates {{{pts(*B('size J',-.09))}}};
\\addlegendentry{{Basis}}
\\addplot[black!60,mark=triangle*,mark size=1.8pt,{EB}] coordinates {{{pts(*B('size mx',.09))}}};
\\addlegendentry{{Spot index}}
\\end{{axis}}''',C('size'),'fig:size'))
# 5 trading by minute
d=r('flow'); g=lambda t,l:d[(d.test==t)&(d['sample']==l)]
def F(t,ttl,yl,leg,extra=''):
    o=f'\\nextgroupplot[title={{{ttl}}},ylabel={{{yl}}}{extra}]\n'
    for l,st,nm in(('set','riskblue,mark=*,mark size=1.3pt','Settlement hours'),('ctl','black!55,mark=o,mark size=1.3pt','Hours without payment')):
        x=g(t,l); o+=f'\\addplot[{st},{EB}] coordinates {{{pts(x.v,x.est,x.se)}}};\n'+(f'\\addlegendentry{{{nm}}}\n' if leg else '')
    return o
x=d[d.test=='taker imbalance large']
w('fig_flow',fig('\\begin{groupplot}[researchaxis,group style={group size=2 by 1,horizontal sep=1.6cm},width=0.48\\linewidth,height=5.4cm,xlabel={Minute relative to settlement},xmin=-5.5,xmax=4.5,xtick={-5,-3,-1,0,2,4}]\n'+F('rel volume','(a) Volume','Kink in volume ratio',True,',legend style={at={(0.03,0.97)},anchor=north west}')+f'\\nextgroupplot[title={{(b) Taker imbalance}},ylabel={{Percentage points per bp}}]\n\\addplot[black!45,densely dotted,thin,forget plot] coordinates {{(-5.5,0) (4.5,0)}};\n\\addplot[riskred,mark=square*,mark size=1.4pt,{EB}] coordinates {{{pts(x.v,100*x.est,100*x.se)}}};\n'+'\\end{groupplot}',C('flow'),'fig:flow'))
# 6 capture
d=r('capture'); a,b=[d[d.test==q] for q in('hedged','unhedged')]
w('fig_capture',fig(f'''\\begin{{axis}}[researchaxis,width=0.86\\linewidth,height=6cm,xmode=log,xmin=0.45,xmax=170,ymin=-15,ymax=125,xtick={{0.5,1,2,5,10,20,50,100}},xticklabels={{0.5,1,2,5,10,20,50,100}},xlabel={{Mean absolute payment (bp, log scale)}},ylabel={{Bp per settlement}},legend style={{at={{(0.02,0.98)}},anchor=north west}}]
\\addplot[black!45,densely dotted,domain=0.5:140,samples=60] {{x}};
\\addlegendentry{{Payment}}
\\addplot[riskblue,mark=*,mark size=1.6pt,{EB}] coordinates {{{pts(a.absF.round(2),a.est,a.se)}}};
\\addlegendentry{{Hedged with spot}}
\\addplot[riskred,mark=square*,mark size=1.6pt,{EB}] coordinates {{{pts(b.absF.round(2),b.est,b.se)}}};
\\addlegendentry{{Perpetual only}}
\\end{{axis}}''',C('capture'),'fig:capture'))
# 7 heterogeneity
d=r('mod'); y=d[d.test=='year']; q=d[d.test=='q vbase']; v=d[d.test=='q sg']
hb=lambda x,off,st,l:f'\\addplot[{st},{EB}] coordinates {{{pts(np.asarray(x.v,float)+off,x.est,x.se)}}};\n'+(f'\\addlegendentry{{{l}}}\n' if l else '')
w('fig_het',fig(f'''\\begin{{groupplot}}[researchaxis,group style={{group size=2 by 1,horizontal sep=1.3cm}},width=0.5\\linewidth,height=5.2cm,ymin=-0.2,ymax=0.8]
\\nextgroupplot[title={{(a) Year}},ylabel={{Kink in the basis}},xmin=2019.5,xmax=2026.5,xtick={{2020,2022,2024,2026}},x tick label style={{/pgf/number format/1000 sep=}}]
'''+hb(y,0,'riskblue,mark=*,mark size=1.6pt','')+'\\nextgroupplot[title={(b) Contract-hour quintile},xlabel={Quintile (low to high)},xmin=0.5,xmax=5.5,xtick={1,...,5},legend style={at={(0.03,0.97)},anchor=north west}]\n'+hb(q,-.06,'riskred,mark=square*,mark size=1.6pt','Dollar volume')+hb(v,.06,'black!60,mark=triangle*,mark size=1.8pt','Basis noise')+'\\end{groupplot}',C('het'),'fig:het'))
# 8 bandwidth
d=r('sens'); d=d[d.test=='bandwidth']
w('fig_bw',fig(f'''\\begin{{axis}}[researchaxis,width=0.8\\linewidth,height=5.2cm,xmin=2,xmax=21,ymin=-0.15,ymax=0.5,xlabel={{Bandwidth outside the edge (bp)}},ylabel={{Kink in the basis}},legend style={{at={{(0.98,0.5)}},anchor=east}}]
'''+hb(d[d['sample']=='set'],0,'riskblue,mark=*,mark size=1.5pt','Settlement hours')+hb(d[d['sample']=='ctl'],0,'black!55,mark=o,mark size=1.5pt','Hours without payment')+'\\end{axis}',C('bw'),'fig:bw'))
print(os.listdir(G))
