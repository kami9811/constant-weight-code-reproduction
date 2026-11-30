"""Exact Schur column filter with an integer size guard and a bigint fallback."""
import math
import numpy as np
from flint import fmpz_mat
from exact_math import pivots_if_psd
def leverage(st,U):
    B=st.B.tolist();J=pivots_if_psd(B)
    if J is None:return U[:0]
    if not len(U):return U
    Z,D=fmpz_mat([[B[i][j]for j in J]for i in J]).inv().numer_denom()
    D=int(D);T=[[int(Z[i,j])for j in range(len(J))]for i in range(len(J))]
    C=math.lcm(*st.counts);K=max(abs(x)for row in T for x in row)
    V=max(sum(abs(B[i][j])for i in J)for j in range(len(B)))
    # 1+sum of column entries <=12, class size <=26, and sum k_i <=11.
    bound=max(12*K*V+12*D,8*C*144*K+D*26*11*C,8*C*D,26*26*C)
    kind=np.int64 if bound<2**62 else object
    T=np.asarray(T,dtype=kind);Y=np.column_stack([np.ones(len(U),dtype=np.int64),U]).astype(kind)
    P=Y[:,J]@T;valid=np.ones(len(U),dtype=bool)
    for j in set(range(len(B)))-set(J):
        valid&=P@np.asarray([B[i][j]for i in J],dtype=kind)==D*Y[:,j]
    extra=sum(v*(n-v)*(C//n)for v,n in zip(Y[:,1:].T,st.counts))
    valid&=8*C*(P*Y[:,J]).sum(axis=1)+D*extra<=8*C*D
    return U[valid]
