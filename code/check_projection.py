"""Exact rational diagnostics, using SymPy. The probability estimates are analytic."""
import sympy as sp

R = sp.Rational


def unit_vector(n):
    a = sp.Matrix([R(1, 10000 * (i + 2)) for i in range(n - 1)])
    return sp.Matrix.vstack(2*a, sp.Matrix([1-a.dot(a)])) / (1+a.dot(a))


def column_update(M, H, t, s, v):
    assert t*t + s*s == 1 and v.dot(v) == 1
    d = (t-1)*M*v + s*H
    new = M + d*v.T
    reverse = s*M*v - t*H
    assert (t-1)*new*v + s*reverse == -d
    return new, d


def check(k, r, sigma, t, s):
    n = k + 2
    assert r*r + sigma*sigma == 1
    one, I = sp.ones(k, 1), sp.eye(k)
    P = I-one*one.T/k
    p, q = sp.Matrix(range(1,k+1)), sp.Matrix(range(k,0,-1))
    p, q = p/sum(p), q/sum(q)
    v = unit_vector(n)
    A = -3*sp.ones(n,n)
    A[:k,:k] = (I-one*p.T)*sp.diag(*range(1,k+1))*(I-q*one.T) + one*one.T
    if r < 0:
        A[:k,k:] = 3*sp.ones(k,n-k)
    Z = -3*sp.ones(n,n)
    Z[:k,:k] = (I-one*p.T)*sp.diag(*range(k,2*k)) + one*one.T/7
    B = r*A + sigma*Z
    H1 = sp.Matrix([R((3*i+1)%5-2, 7) for i in range(n)])
    H2 = sp.Matrix([R((7*i+2)%9-4, 9) for i in range(n)])
    H1 += (3 if r < 0 else -3)*sp.ones(n,1)
    H2 -= 3*sp.ones(n,1)
    H_B = r*H1 + sigma*H2
    A1, da = column_update(A,H1,t,s,v)
    B1, db = column_update(B,H_B,t,s,v)
    P0 = one*one.T/k
    def extended(M):
        part = P*M[:k,:k]*P
        K = sp.zeros(n,n)
        K[:k,:k] = (part+P0).inv()-P0
        assert (K*M).trace() == k-1
        assert K*M*K == K
        return K
    KA, KB = extended(A), extended(B)
    DA, DB = 1+v.dot(KA*da), 1+v.dot(KB*db)
    assert DA*DB != 0
    x, y = sp.Matrix.vstack(p,sp.zeros(2,1)), sp.Matrix.vstack(q,sp.zeros(2,1))
    x1 = x-KB.T*v*db.dot(x)/DB
    y1 = y-KA*da*v.dot(y)/DA
    assert db.dot(x1)*DB == db.dot(x)
    assert v.dot(y1)*DA == v.dot(y)
    for M0,M1,old,new in [(A,A1,y,y1),(B.T,B1.T,x,x1)]:
        assert sum(old) == sum(new) == 1 and min(new[:k,0]) > 0
        for M,u in [(M0,old),(M1,new)]:
            scores = M*u
            assert all(z == scores[0] for z in scores[:k,0])
            assert max(scores[k:,0]) < scores[0]
            direct = M[:k,:k].inv()*one
            assert direct/sum(direct) == u[:k,0]
    for M,K,H,D in [(A,KA,H1,DA),(B,KB,H_B,DB)]:
        # Choose g=L*v, z=L*H/sqrt(n); verify the quadratic after rescaling.
        L = R(9,5)
        g = L*v
        assert D*g.dot(g)/n == (g.dot(g)+s*g.dot(K*(L*H))
                                -(1-t)*g.dot(K*M*g))/n


if __name__ == '__main__':
    cases = 0
    for k in [3,4,5,6]:
        for r,sigma in [(-1,0),(-R(3,5),R(4,5)),(0,1),(R(3,5),R(4,5)),(1,0)]:
            for t,s in [(0,1),(R(3,5),R(4,5)),(R(99,101),R(20,101))]:
                check(k,r,sigma,t,s)
                cases += 1
    print('PASS', cases, 'rational examples, support sizes 3 through 6')
    print('PASS direct solves, strict exterior tests, reverse replacement')
    print('PASS inverse identities, denominator polynomials and traces')
