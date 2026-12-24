"""S3/S4/S5 preparation: how many settlements are capped, and where are the caps?"""
import sys; from lib import *
for p in('disc','conf'):
    D=panel(p,['b-1','b0']); S=D[D.set].copy(); fh=(S.R+np.clip(S.I-S.R,-5,5))*S.k; cap=(S.F.abs()<fh.abs()-1)&(S.z.abs()>20); big=S.z.abs()>20
    print(p,'large',int(big.sum()),'paid at least 1bp less than formula',int(cap.sum()),'contracts',S.sid[cap].nunique()); print(S.F[cap].abs().round(1).value_counts().head(12).to_dict()); print('|z| at capped',S.z[cap].abs().quantile([.05,.25,.5,.75,.95]).round(0).tolist(),'share |z|>200',float((S.z[cap].abs()>200).mean()))
