#!/usr/bin/env python3
"""Check selected identities in Sections 5-6 over the rational numbers.

SO(3) uses 3 x 3 real matrices. SU(3) uses the equivalent 6 x 6 real
matrices, with Frobenius products twice the complex real-trace products.
No finite checks in this file establish the estimates for Gibbs states.
"""
from fractions import Fraction as Q
from functools import reduce

if not __debug__:
    raise SystemExit("Run without -O: these checks use assert.")


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def transpose(A):
    return tuple(zip(*A))


def add(A, B):
    return tuple(tuple(a+b for a, b in zip(x, y)) for x, y in zip(A, B))


def scale(c, A):
    return tuple(tuple(c*a for a in row) for row in A)


def sub(A, B):
    return add(A, scale(-1, B))


def ip(A, B):
    return sum(a*b for row, col in zip(A, B) for a, b in zip(row, col))


def mm(A, B):
    Bt = transpose(B)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in Bt)
                 for row in A)


def prod(*args):
    return reduce(mm, args)


def adj(P, A):
    return prod(P, A, transpose(P))


def ident(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def plane(i, j, k):
    # Rational point on the unit circle.
    x, y = Q(1-k*k, 1+k*k), Q(2*k, 1+k*k)
    A = [list(row) for row in ident(3)]
    A[i][i], A[j][j], A[i][j], A[j][i] = x, x, -y, y
    return tuple(map(tuple, A))


def block(A, B):
    # Complex A+iB as [[A,-B],[B,A]].
    return (tuple(r+s for r, s in zip(A, scale(-1, B)))
            + tuple(r+s for r, s in zip(B, A)))


I3 = ident(3)
O3 = scale(0, I3)
J = block(O3, I3)


def rotation(k, n):
    A = prod(plane(0, 1, k % 5 + 1), plane(1, 2, k % 7 + 1),
             plane(2, 0, k % 3 + 1))
    if n == 3:
        return A
    j = (k % 4) + 1
    c, s = Q(1-j*j, 1+j*j), Q(2*j, 1+j*j)
    # Multiply the first two complex coordinates by opposite phases.
    D = block(((c,0,0),(0,c,0),(0,0,1)), ((s,0,0),(0,-s,0),(0,0,0)))
    return mm(block(A, O3), D)


def projection(A):
    # Inputs in the SU(3) test commute with the complex structure J.
    B = scale(Q(1, 2), sub(A, transpose(A)))
    if len(B) == 6:
        assert mm(J, A) == mm(A, J)
        B = sub(B, scale(ip(J, B)*Q(1, 6), J))
        assert ip(J, B) == 0
    return B


def jetmul(X, Y):
    """Ordinary product rule through order two, derivatives at zero."""
    a, da, dda = X
    b, db, ddb = Y
    return (mm(a,b), add(mm(da,b), mm(a,db)),
            add(add(mm(dda,b), scale(2, mm(da,db))), mm(a,ddb)))


def jet(X, v):
    return X, mm(v, X), prod(v, v, X)


def reverse(z):
    return tuple(transpose(x) for x in z)


def test(n, seed):
    R = lambda j: rotation(13*seed+j, n)
    eye, zero = ident(n), scale(0, ident(n))
    X = [R(j) for j in range(4)]
    Y = [R(5+j) for j in range(4)]
    assert all(mm(x, transpose(x)) == eye for x in X+Y)
    assert mm(X[0], X[1]) != mm(X[1], X[0])
    v = projection(R(11))
    assert ip(v, v) > 0
    P, W = R(9), R(10)
    u, w = adj(transpose(P), v), adj(transpose(W), v)

    # The mixed derivative of log K uses the real trace in the embedding.
    x, y = X[0], Y[0]
    dx, dy = mm(u, x), mm(w, y)
    E = projection(mm(x, transpose(y)))
    assert ip(dx, y) == -ip(v, adj(P, E))
    assert ip(x, dy) == ip(v, adj(W, E))
    assert ip(dx, x) == ip(y, dy) == 0
    assert ip(dx, dx) == ip(dy, dy) == ip(v, v)
    assert ip(dx, dy)**2 <= ip(dx, dx)*ip(dy, dy)

    # Two varied parallel links. The opposite traversal is a transpose.
    jets = [jet(x, H) for x, H in zip(X, (zero, u, zero, w))]
    q, dq, ddq = reduce(jetmul, (jets[0], jets[1], reverse(jets[2]),
                                 reverse(jets[3])))
    a = adj(X[0], u)
    assert dq == sub(mm(a, q), mm(q, w))
    hess = sub(add(mm(a, a), mm(w, w)), scale(2, mm(w, a)))
    assert tr(ddq) == tr(mm(hess, q))
    assert tr(hess) == -ip(sub(a, w), sub(a, w))

    # A changing prefix rotates about v. Projection on v kills this term.
    Z = projection(q)
    assert ip(v, sub(mm(v, Z), mm(Z, v))) == 0
    assert adj(P, Z) == projection(adj(P, q))
    assert adj(P, u) == v

    # Insert each Qe*=Ye Xe* or Qe=Xe Ye* at its actual location.
    # Independently expand the first variation directly on the four links.
    prefix, insert, linear = eye, eye, zero
    direct = []
    for i, (x, y) in enumerate(zip(X, Y)):
        Qe = mm(x, transpose(y))
        e = projection(Qe)
        z = jet(x, e)
        if i < 2:
            direct.append(z)
            insert = mm(insert, adj(prefix, transpose(Qe)))
            linear = add(linear, adj(prefix, e))
            prefix = mm(prefix, x)
        else:
            direct.append(reverse(z))
            prefix = mm(prefix, transpose(x))
            insert = mm(insert, adj(prefix, Qe))
            linear = sub(linear, adj(prefix, e))
    yloop = prod(Y[0], Y[1], transpose(Y[2]), transpose(Y[3]))
    assert prefix == q and mm(insert, prefix) == yloop
    assert reduce(jetmul, direct)[1] == mm(linear, q)


if __name__ == "__main__":
    for n, group in ((3, "SO(3)"), (6, "SU(3) in real coordinates")):
        for seed in range(1, 9):
            test(n, seed)
        print(group + ": 8 exact noncommutative tests passed")
    print("PASS (crossing signs, frame, plaquette Hessian, ordered products)")
