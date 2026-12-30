"""Check the formulas on pp. 2, 5 and 6 using noncommuting unitary matrices."""
from functools import reduce
from operator import matmul
import numpy as np

rng = np.random.default_rng(1201226)

def random_su(n):
    x = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    q, _ = np.linalg.qr(x)
    q[:,0] /= np.linalg.det(q)
    return q

def star(x):
    return x.conj().T

def check(n,m):
    identity = np.eye(n)
    X = {(i,j): random_su(n) if i == m-1 else identity
         for i in range(m) for j in range(m)}
    V = {(i,j): random_su(n) if i != 0 or j == m-1 else identity
         for i in range(m) for j in range(m)}
    A,B = X[m-1,0],V[0,m-1]
    order = [(i,j) for j in range(m) for i in reversed(range(m))]
    def faces(x,v):
        return [x[i,j] @ v[(i+1)%m,j] @ star(x[i,(j+1)%m]) @ star(v[i,j])
                for i,j in order]
    P = faces(X,V)
    Y = [identity]
    for p in P:
        Y.append(Y[-1] @ p)
    def equal(u,v):
        np.testing.assert_allclose(u,v,atol=2e-12,rtol=0)
    equal(Y[-1], A @ B @ star(A) @ star(B))
    for i,j in order:
        if i == m-1:
            equal(X[i,j], star(Y[j*m]) @ A)
        if i:
            equal(V[i,j], star(Y[(j+1)*m-i]) @ Y[(j+1)*m] @ V[0,j])
    omega = np.exp(2j*np.pi/n)
    for k in range(n):
        twisted = Y[:-1] + [omega**k * Y[-1]]
        for l in range(1,m*m+1):
            equal(star(twisted[l-1]) @ twisted[l],
                  P[l-1] * (omega**k if l == m*m else 1))
    # Independent changes of lift. Total winding modulo n cancels.
    xx = {e:x*omega**rng.integers(n) for e,x in X.items()}
    vv = {e:v*omega**rng.integers(n) for e,v in V.items()}
    Q = faces(xx,vv)
    equal(reduce(matmul,Q),Y[-1])
    if n == 2:
        def sign_test(seq):
            angles = np.arccos(np.clip([np.trace(p).real/2 for p in seq], -1, 1))
            return np.prod(np.clip((np.pi/2 - angles)*np.pi*m*m/8,-1,1))
        equal(sign_test(P),sign_test(Q))

if __name__ == '__main__':
    for rank in (2,3,4,5):
        for width in (4,6,8):
            check(rank,width)
    print("12 rank/grid pairs passed, including all single-face twists.")
