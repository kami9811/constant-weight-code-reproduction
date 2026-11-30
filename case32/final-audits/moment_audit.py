"""Check the search's column moment equations against direct augmented-incidence Gram products."""
from pathlib import Path
import itertools
import os
import sys
import numpy as np

def run(case, target):
    from quickscreen import Frame
    f = Frame(case)
    # Rows Y consist of 1, the load-10 indicator, and all 26 incidence rows.
    D = np.zeros((26, 26), dtype=np.int64)
    for i, j in f.g:
        D[i, j] += 1
        D[j, i] += 1
    G = np.zeros((28, 28), dtype=np.int64)
    G[:2, :2] = [[32, 14], [14, 14]]
    G[0, 2:] = G[2:, 0] = 13
    G[1, 2:] = G[2:, 1] = 5 + D.sum(axis=0)
    G[2:, 2:] = 8 * np.eye(26, dtype=np.int64) + 5 - D
    Q = np.diag([-4, 1] + [1] * 26)
    # T=Y.T Q Y - 7 I, so T Y.T = Y.T (Q G-7 I).
    TG = Q @ G - 7 * np.eye(28, dtype=np.int64)
    T2 = Q @ G @ Q - 14 * Q
    for i, (c, m) in enumerate(f.types):
        x = [m >> k & 1 for k in range(f.n)]
        h = 10 + c - sum(x)
        y = np.array([1, 1-c, *x, *([1]*h), *([0]*(26-f.n-h))], np.int64)
        t1, ta, *tx = y @ TG
        tt = int(y @ T2 @ y) + 49
        feature = [ta, t1, (tt-t1)//2, *tx[:f.n]]
        A, b = f.system(np.array([i]), np.array([[0]]), [i], [[0]])
        assert np.array_equal(b[-len(feature):], feature)
        assert np.array_equal(f.fb[:2], [14,18])
        assert np.array_equal(f.fb[2:2+f.n], G[1,2:2+f.n])
        assert np.array_equal(f.fb[2+f.n:2+2*f.n], G[0,2:2+f.n]-G[1,2:2+f.n])
    # T_ij and (T^2)_ij depend on the ordinary rows only through their intersection.
    # Use one representative per ordered orbit of the exceptional support pair.
    least = f.grp.min(axis=0)
    count = 0
    for i, (c, m) in enumerate(f.types):
        if least[m] != m:
            continue
        stab = f.grp[f.grp[:,m]==m].min(axis=0)
        x = [m >> k & 1 for k in range(f.n)]
        h = 10 + c - sum(x)
        left = np.array([1, 1-c, *x, *([1]*h), *([0]*(26-f.n-h))], dtype=np.int64)
        row = left @ T2
        for j, (d, n) in enumerate(f.types):
            if n != stab[n]:
                continue
            z = [n >> k & 1 for k in range(f.n)]
            r = 10+d-sum(z)
            for t, unused in f.edge(i,j):
                ell = t+4-int(c==d==0)
                s = ell-(m&n).bit_count()
                rest = [1]*s+[0]*(h-s)+[1]*(r-s)+[0]*(26-f.n-h-r+s)
                right = np.array([1,1-d,*z,*rest], dtype=np.int64)
                assert left @ Q @ right == t
                want = row @ right
                A, b = f.system(np.array([i]), np.array([[0,t]]), [i,j], [[0,t],[t,0]])
                assert b[-1] == want
                count += 1
    print(case, len(f.types), "all single columns verified;", count,
          "ordered pair overlaps checked by direct T and T^2 products", flush=True)

if __name__ == "__main__":
    where = Path(sys.argv[1]).resolve()
    os.chdir(where)
    sys.path[:0] = [str(where), str(where.parent)]
    for case in (2,7,10):
        run(case, where)
