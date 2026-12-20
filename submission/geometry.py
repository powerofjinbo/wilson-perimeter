#!/usr/bin/env python3
"""Finite checks of cuts, link orientations and frame supports. Python 3.9+."""
from itertools import combinations, product
from collections import defaultdict

if not __debug__:
    raise SystemExit("Run without -O: these checks use assert.")


def diagonal_tori():
    """Coordinates are u=x+y, v=x-y mod 2N, z mod N. Test both normals."""
    examples = crossings = shared = 0
    for n in range(4, 10):
        steps = ((1, 1, 0), (1, -1, 0), (0, 0, 1))

        def add(x, h):
            return ((x[0] + h[0]) % (2*n), (x[1] + h[1]) % (2*n),
                    (x[2] + h[2]) % n)

        sites = [(u, v, z) for u, v, z in product(range(2*n), range(2*n), range(n))
                 if (u-v) % 2 == 0]
        assert len(sites) == 2*n**3
        squares = []
        for x in sites:
            for i, j in combinations(range(3), 2):
                y, z = add(x, steps[i]), add(x, steps[j])
                squares.append((i, j, (x, y, add(y, steps[j]), z)))
        for normal, offset in product(range(2), range(2*n)):
            def reflect(x):
                v = list(x)
                v[normal] = (2*offset-v[normal]) % (2*n)
                return tuple(v)

            def side(x):
                h = (x[normal]-offset) % (2*n)
                return 0 if h in (0, n) else (1 if h < n else -1)

            signs = {x: side(x) for x in sites}
            for x in sites:
                y = reflect(x)
                assert reflect(y) == x and signs[y] == -signs[x]
                assert (x == y) == (signs[x] == 0)
                for step in steps:
                    assert signs[x]*signs[add(x, step)] != -1
            per_cut = [0, 0]
            for i, j, square in squares:
                examples += 1
                sides = [signs[x] for x in square]
                if all(t == 0 for t in sides):
                    shared += 1
                if 1 in sides and -1 in sides:
                    assert (i, j) == (0, 1)
                    assert sides.count(0) == 2
                    k = sides.index(1)
                    assert sides[(k+2) % 4] == -1
                    assert reflect(square[k]) == square[(k+2) % 4]
                    cut = (square[(k+1) % 4][normal]-offset) % (2*n)
                    assert cut in (0, n)
                    per_cut[cut//n] += 1
                    crossings += 1
            assert per_cut == [n*n, n*n]
    # On a direct torus the 'opposite' level is not fixed.
    for period in range(4, 20, 2):
        opposite = [(x, y) for x, y in product(range(period), repeat=2)
                    if (x-y) % period == period//2]
        assert len(opposite) == period
        assert all((y, x) in opposite and (y, x) != (x, y) for x, y in opposite)
    assert shared == 0  # one transverse axis in this three-dimensional test
    print("Tilted tori, N=4..9: %d plaquette/cut tests, %d crossings" %
          (examples, crossings))


def bend():
    # Each half-path is kept in traversal order. Cauchy--Schwarz glues
    # the inverse path to the reflected path.
    for n in range(1, 25):
        x, y, o = (n, 0), (0, n), (0, 0)
        first = lambda a: (a[1], a[0])
        second = lambda a: (n-a[1], n-a[0])
        straight = [(i, 0) for i in range(n+1)]
        elbow = straight[::-1] + [first(a) for a in straight[1:]]
        assert elbow[0] == x and elbow[n] == o and elbow[-1] == y
        for t in range(n+1):
            assert first((n, t)) == (t, n)
            for endpoint in [(n, t), (t, n)]:
                assert sum(second(endpoint)) <= n
        square = elbow[::-1] + [second(a) for a in elbow[1:]]
        assert square[0] == square[-1]
        assert len(set(square)) == 4*n
        for a, b in zip(square, square[1:]):
            assert sum(abs(u-v) for u, v in zip(a, b)) == 1
            assert any(u == v and u in (0, n) for u, v in zip(a, b))
    print("Two reflections: all square perimeters, n=1..24")


def profile(L, center):
    for k in range(L+1, 3*L):
        for j in range(L+1, 3*L):
            yield (center+k, j), (L-abs(k-2*L))*(L-abs(j-2*L))


def frame():
    # m=2 spatial dimensions. All weights scaled by L^4.
    checks = 0
    for L in (2, 3, 4, 7, 12, 19):
        for ell in (3, 8):
            for r in range(ell):
                c = 6*r*L
                a = dict(profile(L, c))
                assert sum(a.values()) == L**4
                edges = defaultdict(int)
                for (x, y), weight in a.items():
                    edges[x, y, 2] += weight
                    edges[x+1, y, 3] += weight
                    edges[x, y+1, 2] -= weight
                    edges[x, y, 3] -= weight
                    for i in range(ell):
                        # Third-direction links on the prefix and two sides.
                        for k in (x, x+1):
                            assert (12*i*L + L <= 2*k <= 12*i*L+10*L) == (i == r)
                for (x, y, i), value in edges.items():
                    if i == 2:
                        expected = a.get((x,y),0)-a.get((x,y-1),0)
                    else:
                        expected = a.get((x-1,y),0)-a.get((x,y),0)
                    assert expected == value and abs(value) <= L
                    checks += 1
                # Exact energy of the discrete derivative of the 2D tent.
                one_factor = L*(2*L*L+1)//3
                assert sum(u*u for u in edges.values()) == 4*L*one_factor
    print("Disjoint columns and discrete curl: %d signed link checks" % checks)


if __name__ == "__main__":
    diagonal_tori()
    bend()
    frame()
    print("PASS (finite geometry examples)")
