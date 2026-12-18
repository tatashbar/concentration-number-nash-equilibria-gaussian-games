"""Small exact support enumeration in Q(sqrt(319)), without a numerical solver.

A,B depend on the same integer X,Y. Positive rescaling of B removes
the denominator 20 at -9/20. Integer examples are algebraic diagnostics
and are not samples from the continuous Gaussian distribution.
"""
from itertools import combinations, permutations
from random import Random
import math

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def mul(x,y):
    a,b=x
    c,d=y
    return a*c+319*b*d, a*d+b*c

def sign(x):
    a,b=x
    if a*b>=0:
        return (a+b>0)-(a+b<0)
    return (1 if a>0 else -1)*(1 if a*a>319*b*b else -1)

def dot(a,b):
    z=(0,0)
    for e,f in zip(a,b):
        z=add(z,mul(e,f))
    return z

def det(a):
    z=(0,0)
    for perm in permutations(range(len(a))):
        inv=sum(i>j for h,i in enumerate(perm) for j in perm[h+1:])
        prod=((-1)**inv,0)
        for h,i in enumerate(perm):
            prod=mul(prod,a[h][i])
        z=add(z,prod)
    return z

def accepts(M,I,J):
    # A null direction on the support is the vector of signed minors
    # of the active-row differences. Its scale cancels from all tests.
    D=[[add(M[i][j],mul((-1,0),M[I[0]][j])) for j in J] for i in I[1:]]
    x=[mul(((-1)**l,0),det([row[:l]+row[l+1:] for row in D]))
       for l in range(len(J))]
    assert all(sign(a) for a in x), 'degenerate active test'
    x=[mul((sign(x[0]),0),z) for z in x]
    assert all(dot(row,x)==(0,0) for row in D)
    if any(sign(z)<0 for z in x):
        return False
    score=[dot([row[j] for j in J],x) for row in M]
    slack=[sign(add(score[I[0]],mul((-1,0),score[i])))
           for i in range(len(M)) if i not in I]
    assert 0 not in slack, 'extra tie'
    return all(a>0 for a in slack)

def count(A,B):
    n=len(A)
    Btrans=list(zip(*B))
    out=[]
    for k in range(1,n+1):
        supports=list(combinations(range(n),k))
        out.append(sum(accepts(A,I,J) and accepts(Btrans,J,I)
                       for I in supports for J in supports))
    return out

def main():
    rng=Random(69380453)
    n=4
    print('Exact example counts by support size k = 1,2,3,4')
    for sample in range(10):
        X,Y=([[rng.randrange(-10**8,10**8) for j in range(n)] for i in range(n)] for _ in range(2))
        A=[[(x,0) for x in row] for row in X]
        for r,rule in [('-1',lambda x,y:(-x,0)),('-9/20',lambda x,y:(-9*x,y)),
                       ('0',lambda x,y:(y,0)),('1',lambda x,y:(x,0))]:
            B=[[rule(X[i][j],Y[i][j]) for j in range(n)] for i in range(n)]
            hist=count(A,B)
            assert sum(hist)%2==1 and sum(hist)<=math.comb(2*n,n)
            if r=='-1':
                assert sum(hist)==1
            if r=='1':
                assert hist[0]>=1
            print(sample,r,*hist,'total',sum(hist))
    print('PASS 40 integer-input games, including exact quadratic-field coefficients at -9/20')

if __name__=='__main__':
    main()
