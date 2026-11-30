"""Small exact linear-algebra routines for the research certificates. Standard library only."""
from fractions import Fraction
from functools import reduce
from math import gcd, lcm


def pivots_if_psd(matrix):
    """Return a nonsingular principal support, or None if an exact Schur test fails."""
    rem=list(range(len(matrix)))
    a=[list(map(int,row)) for row in matrix]
    pivots=[]
    while rem:
        d=a[0][0]
        if d<0 or (d==0 and any(a[0])):return None
        if d:
            pivots.append(rem[0])
            b=[[d*a[i][j]-a[i][0]*a[0][j] for j in range(1,len(a))] for i in range(1,len(a))]
            g=reduce(gcd,(v for row in b for v in row),0) or 1
            a=[[v//g for v in row] for row in b]
        else:
            a=[row[1:] for row in a[1:]]
        rem=rem[1:]
    return pivots


def inverse(matrix):
    n=len(matrix)
    a=[[Fraction(x) for x in row]+[Fraction(int(i==j)) for j in range(n)] for i,row in enumerate(matrix)]
    for j in range(n):
        assert a[j][j]>0
        a[j]=[t/a[j][j] for t in a[j]]
        for i in range(n):
            if i!=j and a[i][j]:
                a[i]=[p-a[i][j]*q for p,q in zip(a[i],a[j])]
    return [row[n:] for row in a]


def integer_quadratic(matrix):
    """For a PSD Gram matrix give a lattice membership and projection formula.

    For v in its column space the returned integer quadratic divided by the
    denominator is v^T M^+ v. Only entries on support J are used.
    """
    J=pivots_if_psd(matrix)
    if J is None:raise ValueError('indefinite')
    inv=inverse([[matrix[i][j] for j in J] for i in J])
    den=lcm(*(x.denominator for row in inv for x in row))
    A=[[int(x*den) for x in row] for row in inv]
    rhs=[]
    for i in range(len(matrix)):
        if i not in J:
            rhs.append((i,[sum(matrix[i][j]*A[k][h] for k,j in enumerate(J)) for h in range(len(J))]))
    def norm(v):
        y=[v[j] for j in J]
        if any(sum(c*u for c,u in zip(row,y))!=den*v[i] for i,row in rhs):return None
        return Fraction(sum(p*sum(a*q for a,q in zip(row,y)) for p,row in zip(y,A)),den)
    return norm


def bounded_vectors(total,bounds):
    """Yield nonnegative integer vectors with a fixed sum and coordinate upper bounds."""
    def visit(i,left,prefix):
        if i==len(bounds):
            if left==0:yield prefix
            return
        minimum=max(0,left-suffix[i+1])
        for k in range(minimum,min(left,bounds[i])+1):
            yield from visit(i+1,left-k,prefix+(k,))
    suffix=[0]*(len(bounds)+1)
    for i in range(len(bounds)-1,-1,-1):suffix[i]=suffix[i+1]+bounds[i]
    yield from visit(0,total,())
