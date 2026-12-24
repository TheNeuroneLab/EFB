"""Compact cache of the analysis panel for the third round."""
from lib import *
for p in('conf','disc'):
    D=panel(p,['b-1','b0','x0','vbase']); D['J']=trim(D.b0-D['b-1']); D['mx']=mktadj(D,'x0'); D['tot']=D.J+D.mx
    O=dict(t=D.t.values.astype(np.int32),sid=D.sid.values.astype(np.int32),n=D.n.values.astype(np.int8),new=D.new.values.astype(bool),set=D.set.values.astype(bool),**{c:D[c].values.astype(np.float32) for c in('F','k','I','z','sg','J','mx','tot','vbase')})
    for c,v in O.items(): np.save(f'{ROOT}/data/panel/r3_{p}_{c}.npy',v)
    print(p,len(D),int(D.set.sum()))
