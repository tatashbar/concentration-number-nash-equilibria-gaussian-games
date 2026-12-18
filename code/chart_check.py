#!/usr/bin/env python3
"""Exact finite-dimensional diagnostics for the paired Gaussian tie chart.

Run with Python 3 and SymPy.  No floating-point calculations or input files.
The basis E = [e_1-e_k,...,e_{k-1}-e_k] allows all products to stay
rational.  In the contrast identities, conjugation by Q^(-1/2), where
Q=E.T*E, changes to an orthonormal basis.  In the scalar tests we use
1^T rather than e^T, so divide a scalar row by sqrt(k) for e^T.
Covariances are for unit noise.  Multiplication of the two payoff
noises by s multiplies each covariance by s^2.

These are tests on examples.  They do not prove the general lemma.
"""
from sympy import Matrix, Rational as R, diag, eye, kronecker_product as kron
from sympy import ones, symbols, zeros, __version__


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def psd(A, label):
    """Exact Schur pivots including zero rows of a semidefinite matrix."""
    require(A == A.T, label + ' symmetry')
    while A.rows:
        pivot = A[0, 0]
        b = A[1:, 0]
        require(pivot >= 0, label + ' negative pivot')
        A = A[1:, 1:]
        if pivot == 0:
            require(b == zeros(b.rows, 1), label + ' nonzero off-diagonal')
        else:
            A -= b*b.T/pivot


def frame(k):
    I = eye(k)
    one = ones(k, 1)
    E = I[:, :-1] - I[:, -1]*ones(1, k-1)
    Q = E.T*E
    P = I - one*one.T/k
    require(Q.det() == k and E*Q.inv()*E.T == P, 'contrast coordinates')
    return one, E, Q


def vec(M):
    return M.reshape(M.rows*M.cols, 1)


def affine_test(k, x, y, A, B):
    """Differentiate the two fixed-sum equations in rational coordinates."""
    d = k-1
    one, E, Q = frame(k)
    dual = Q.inv()*E.T
    a = Matrix(symbols('a0:'+str(d)))
    b = Matrix(symbols('b0:'+str(d)))
    # Affine origins x and y can be any positive vectors.
    X = x+E*a
    Y = y+E*b
    require(one.dot(X).expand() == sum(x) and one.dot(Y).expand() == sum(y),
            'support sums')
    equations = (dual*A*Y).col_join(dual*B.T*X)
    J = equations.jacobian(a.col_join(b))
    CA, CB = E.T*A*E, E.T*B*E
    # det(Q^(-1/2) C Q^(-1/2)) = det(C)/det(Q).
    detA, detB = CA.det()/Q.det(), CB.det()/Q.det()
    require(detA*detB != 0, 'nontrivial chart example')
    require(J == Matrix.vstack(Matrix.hstack(zeros(d), Q.inv()*CA),
                               Matrix.hstack(Q.inv()*CB.T, zeros(d))),
            'off-diagonal chart derivative')
    require(J.det() == (-1)**d*detA*detB, 'chart Jacobian sign and volume')
    # The two raw projected equations E.T*(score) have joint Jacobian
    # det(Q)^2 times larger.  Their density on the zero set is det(Q)
    # times smaller than that of the orthonormal contrasts, and the
    # product of the two fixed-sum volume factors is det(Q).
    raw = (E.T*A*Y).col_join(E.T*B.T*X)
    require(raw.jacobian(a.col_join(b)).det() == Q.det()**2*J.det(),
            'raw chart volume')


def regression_test(x, y, A, B, r):
    k = x.rows
    d, size = k-1, k*k
    one, E, Q = frame(k)
    nx, ny = x.dot(x), y.dot(y)
    a2, b2 = sum(x)**2/(k*nx), sum(y)**2/(k*ny)
    X, Y = E.T*x, E.T*y
    # Row-major input is (vec H1, vec H2).  Its covariance equals
    # that of (vec H1, vec(r H1+sqrt(1-r^2) G)) even for r=+/-1.
    C = kron(Matrix([[1, r], [r, 1]]), eye(size))
    T = diag(kron(E.T, y.T), kron(x.T, E.T))
    U = diag(kron(one.T, y.T), kron(x.T, one.T))
    V = T*C*T.T
    expected = Matrix.vstack(Matrix.hstack(ny*Q, r*X*Y.T),
                             Matrix.hstack(r*Y*X.T, nx*Q))
    require(V == expected, 'paired contrast covariance')
    denominator = 1-r*r*(1-a2)*(1-b2)
    require(V.det() == (nx*ny)**d*Q.det()**2*denominator > 0,
            'nonsingular tie density')
    psd(V-min(a2, b2)*diag(ny*Q, nx*Q), 'rescaled tie lower bound')
    # Each unnormalized tie scalar has only the opposite contrast
    # as a cross term.  Their conditional means can depend on both.
    UT = U*C*T.T
    expected_UT = Matrix.vstack(
        Matrix.hstack(zeros(1,d), r*sum(x)*Y.T),
        Matrix.hstack(r*sum(y)*X.T, zeros(1,d)))
    require(UT == expected_UT, 'scalar versus contrast')
    require(U*C*U.T == Matrix([[k*ny, r*sum(x)*sum(y)],
                              [r*sum(x)*sum(y), k*nx]]),
            'scalar covariance')

    means = vec(A).col_join(vec(B))
    target = -(E.T*A*y).col_join(E.T*B.T*x)
    require(T*means == -target, 'row-major convention')
    Vi = V.inv()
    lam = Vi*target
    u, v = E*lam[:d,:], E*lam[d:,:]
    shifts = C*T.T*lam
    da = shifts[:size,:].reshape(k,k)
    db = shifts[size:,:].reshape(k,k)
    require(da == u*y.T+r*x*v.T and db == r*u*y.T+x*v.T,
            'rank-two regression formula')
    require(T*(means+shifts) == zeros(2*d,1), 'conditional expectations tie')
    require(U*shifts == UT*Vi*target, 'tie scalar means')
    require(all(M.rank() <= 2 for M in (da, db, E.T*da*E, E.T*db*E)),
            'mean shift ranks')
    # Only V is inverted. The full paired input law may be singular.
    residual = eye(2*size)-C*T.T*Vi*T
    require(T*residual == zeros(2*d,2*size), 'conditional pins')
    scalar_cov = U*residual*C*residual.T*U.T
    require(scalar_cov == U*C*U.T-UT*Vi*UT.T, 'conditional scalar covariance')
    require(scalar_cov.rank() == (1 if abs(r)==1 else 2), 'scalar rank')
    if abs(r) == 1:
        # x^T H1 y = r x^T H2 y. The two common scores then have
        # only one free scalar after the two contrast constraints.
        tcoeff = (X.T*Q.inv()).row_join(-r*Y.T*Q.inv())
        scoeff = Matrix([[sum(x)/k, -r*sum(y)/k]])
        require((scoeff*U+tcoeff*T)*C == zeros(1,2*size),
                'endpoint scalar compatibility')
        require(scoeff*U*shifts == -tcoeff*target, 'endpoint pinned means')

    block = kron(E.T, E.T)
    gram = kron(Q, Q)
    Px = eye(k)-x*x.T/nx
    Py = eye(k)-y*y.T/ny
    projected = kron(E.T*Px*E, E.T*Py*E)
    psd(projected-a2*b2*gram, 'geometric covariance bound')
    for j, L in enumerate((block.row_join(zeros(d*d,size)),
                           zeros(d*d,size).row_join(block))):
        cov = L*residual*C*residual.T*L.T
        require(cov == gram-L*C*T.T*Vi*T*C*L.T,
                'conditional covariance identity '+str(j))
        psd(cov-projected, 'projected lower bound')
        psd(gram-cov, 'unconditional upper bound')
        psd(cov-a2*b2*gram, 'conditional marginal lower bound')
        # Condition on the first contrast row, then test the remaining
        # coordinates using the correct non-orthonormal Gram metric.
        if d > 1:
            def schur(M):
                return M[d:,d:] - M[d:,:d]*M[:d,:d].inv()*M[:d,d:]
            psd(schur(cov)-a2*b2*schur(gram), 'remaining exposed coordinates')


def main():
    print('SymPy', __version__, '| rational checks, no floating point')
    correlations = (-1, R(-9,20), 0, R(2,3), 1)
    count = 0
    for k in (2,3,4,5):
        # Examples with unrelated sums, nearly sparse coordinates, or
        # exactly zero projected directions.  No unit-length assumption.
        examples = [
            (Matrix([R(i+2,k+i+1) for i in range(k)]),
             Matrix([R(2*k-i,k+2) for i in range(k)])),
            (Matrix([R(7,4)]+[R(1,13)]*(k-1)),
             Matrix([R(1,17)]*(k-1)+[R(5,3)])),
            (ones(k,1)/k, ones(k,1)*R(3,k))]
        A = Matrix(k,k,lambda i,j: R((i+1)*(j+2)+7*(i==j),k+3))
        B = Matrix(k,k,lambda i,j: R((k-i)*(k+1-j)+9*(i==j),k+5))
        for x,y in examples:
            affine_test(k,x,y,A,B)
            for r in correlations:
                regression_test(x,y,A,B,r)
                count += 1
        print('PASS k =',k,'| vector pairs =',len(examples),'| r =',correlations)
    print('PASS',count,'joint regressions and',count//len(correlations),
          'fixed-sum chart Jacobians')
    print('Finite checks only. The general covariance argument is analytic.')


if __name__ == '__main__':
    main()
