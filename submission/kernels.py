#!/usr/bin/env python3
"""Exact finite examples for the two local reductions in Section 2.

The toy kernel is the one-link kernel on {+1,-1} with b=log(2).
These checks exercise the algebra of the proof, not the infinite-volume limit.
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O: these checks use assert.")

bits = (0, 1)
pairs = list(product(bits, repeat=2))
K = ((F(2), F(1, 2)), (F(1, 2), F(2)))
# Multiplying by 2^{-#variables} for normalized Haar would multiply each
# expression on both sides by the same scalar. We use counting measure.


def quadratic(A, x):
    return sum(x[i]*A[i][j]*x[j] for i, j in pairs)


def matrix(f):
    return [[f(i,j) for j in bits] for i in bits]


def psd2(A):
    return (A[0][1] == A[1][0] and A[0][0] >= 0 and A[1][1] >= 0
            and A[0][0]*A[1][1] >= A[0][1]**2)


def solve_K(y):
    a, b = K[0]
    return [(a*y[i]-b*y[1-i])/(a*a-b*b) for i in bits]


def site():
    # A conditional middle patch with an exterior r common to both halves.
    checked = 0
    for r in range(1, 7):
        V = [F(r, 3), F(3, r)]
        f = matrix(lambda z,x: 1+z-3*x+2*z*x)
        D = matrix(lambda x,y: sum(K[x][z]*V[z]*K[z][y] for z in bits))
        M = matrix(lambda x,y: sum(K[x][z]*V[z]*K[z][y]*f[z][x]*f[z][y]
                                  for z in bits))
        assert psd2(D) and psd2(M)
        step = F(1, 2)
        while not psd2(matrix(lambda x,y:D[x][y]-step*M[x][y])):
            step /= 2
        for x,y in pairs:
            u = M[x][y]/D[x][y]
            integrated = sum(K[x][z]*V[z]*K[z][y]*(1-step*u) for z in bits)
            assert integrated == D[x][y]-step*M[x][y]
            checked += 1
    print("Shared slice: %d exact two-step kernel comparisons" % checked)


def bond():
    # x,y are adjacent to the cut. z,w are depth-one variables.
    # Different left/right exterior data are intentional.
    # K = sum_i weight_i u_i u_i^T without square roots.
    features = [(F(5,4), (1,1)), (F(3,4), (1,-1))]
    for x, y in pairs:
        assert K[x][y] == sum(a*v[x]*v[y] for a,v in features)

    def transformed(H, f, u):
        num = [sum(K[x][z]*H[x]*f[x][z]*u[x] for x in bits)
               for z in bits]
        solution = solve_K(num)
        g = [solution[x]/H[x] for x in bits]
        assert all(sum(K[x][z]*H[x]*g[x] for x in bits) == num[z] for z in bits)
        return g

    count = without_division = 0
    for l,r in product(range(1,5),repeat=2):
        h = (F(l), F(1,l))
        k = (F(2,r), F(r,2))
        f = matrix(lambda x,z: x-l*z+x*z)
        g = matrix(lambda y,w: 1+r*y-w+3*y*w)
        G = [(a,transformed(h,f,u),transformed(k,g,u)) for a,u in features]
        for z,w in pairs:
            def weight(x,y):
                return K[z][x]*h[x]*K[x][y]*k[y]*K[y][w]
            raw = sum(weight(x,y)*f[x][z]*g[y][w] for x,y in pairs)
            def numerator(x,y):
                return sum(a*F1[x]*F2[y] for a,F1,F2 in G)
            moved = sum(weight(x,y)*numerator(x,y)/K[x][y] for x,y in pairs)
            wrong = sum(weight(x,y)*numerator(x,y) for x,y in pairs)
            assert raw == moved
            without_division += int(wrong != raw)
            count += 1
    assert without_division > 0
    print("Bond reduction: all %d conditional numerators match" % count)
    print("Negative control: omitting the crossing denominator changes %d/%d" %
          (without_division, count))


if __name__ == "__main__":
    site()
    bond()
    print("PASS (finite transfer-kernel examples)")
