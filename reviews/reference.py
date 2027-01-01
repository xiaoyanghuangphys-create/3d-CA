"""Independent checks for the numerical review. Run python -m reviews.reference."""
from fractions import Fraction as Q
from itertools import product
from functools import cache
from math import lcm, gcd, prod
from random import Random
from pathlib import Path
import json

I = range(4)
D = range(16)
signs = list(product((-1, 1), repeat=2))
h, g = Q(1, 2**25), Q(1, 128)
t = 1-h**2
B = (2**50-1) << 134
N = int(8*(1+t)*B*B)


def mul(a, b):
    # Basis number is bit 0 (i) plus bit 1 (j). Pass j through i.
    z = [0]*4
    for r, s in product(I, repeat=2):
        q = a[r]*b[s]
        if (r & 2) and (s & 1):
            q = -q
        if r & s & 2:
            q = -q
        if r & s & 1:
            q *= t
        z[r ^ s] += q
    return z


def tau(q):
    return [q[0], q[1], -q[2], q[3]]


def J(r):
    return [[1, 1+r*i, r*j, r*i*j] for i, j in signs]


def coords(r, q):
    # Walsh coefficients, subtracting the common i component first.
    w, x, y, z = q
    return [(w + (i*(x-w)+j*y+i*j*z)/r)/4 for i, j in signs]


def data():
    e0 = [1, 1, 0, 0]
    a = J(h)
    b = [mul(e0, mul([1-i/h, i/(h*t), -j/h, i*j/(h*t)], e0))
         for i, j in signs]
    b = [[x/2 for x in row] for row in b]

    def table(r, f):
        def mat(u, v):
            x, y = f(u, v)
            columns = [coords(r, mul(x, mul(q, y))) for q in J(r)]
            return [[B*B*columns[j][i] for j in I] for i in I]
        return {(u, v): mat(u, v) for u, v in product(I, repeat=2)}

    M = table(g, lambda s, u: (a[s], b[u]))
    C = table(Q(1), lambda s, u: (a[s], tau(a[u])))
    E = table(Q(1), lambda s, u: (tau(b[u]), b[s]))

    def swap(inverse):
        # Use S^2 = I to build U and its inverse without matrix inversion.
        op = [[Q(0)]*16 for _ in D]
        for col, (x, y) in enumerate(product(J(Q(1) if inverse else g), repeat=2)):
            if not inverse:
                y = tau(y)
            for k, weight in enumerate([1, 1/t, -1, 1/t]):
                e = [int(i == k) for i in I]
                p, q = mul(x, e), mul(y, e)
                r = g if inverse else Q(1)
                us, vs = coords(r, p), coords(r, tau(q) if inverse else q)
                for row, (u, v) in enumerate(product(us, vs)):
                    op[row][col] += Q(weight, 2) * u*v * (Q(1, B) if inverse else B)
        return op

    U, inv = swap(False), swap(True)
    for A in [U, *M.values(), *C.values(), *E.values()]:
        for row in A:
            assert all(x.denominator == 1 and x > 0 for x in row)
            row[:] = map(int, row)
    den = lcm(*(x.denominator for row in inv for x in row))
    R = [[int(x*den) for x in row] for row in inv]
    assert all(sum(R[i][k]*U[k][j] for k in D) == den*(i == j)
               for i, j in product(D, repeat=2))
    V = {}
    for s, u, v, w in product(I, repeat=4):
        rows = [[sum(R[i][k]*C[s, v][k//4][j//4]*E[u, w][k%4][j%4]
                     for k in D) for j in D] for i in D]
        assert all(x > 0 and x % den == 0 for row in rows for x in row)
        V[s, u, v, w] = [[x//den for x in row] for row in rows]
    H = [[sum(M[s, s][i][j] for s in I) for j in I] for i in I]
    G = [[sum(C[z][i//4][j//4]*E[z][i%4][j%4] for z in C) for j in D] for i in D]
    for A, target in [(H, N), (G, N**2)]:
        inds = range(len(A))
        assert sum(A[i][i] for i in inds) == target
        assert all(A[0][0]*A[i][j] == A[0][j]*A[i][0] for i, j in product(inds, repeat=2))
    return M, C, E, U, V, H, G


def sheet(w, h, mode):
    points = list(product(range(w), range(h)))
    s = {p: rng.randrange(4) for p in points}
    v = {p: rng.randrange(4) for p in points}

    def site(i, j):
        n = M[s[i, j], s[(i+1) % w, j]][v[i, j]][v[i, (j+1) % h]]
        k = (0, n-1, rng.randrange(n))[mode]
        return s[i, j], v[i, j], k

    return [[site(i, j) for j in range(h)] for i in range(w)]


def reference_rank(X, origin=(0, 0), reverse=False):
    """Count all short vertex walks and all lesser words. No DP or prefix matrices."""
    m, n = len(X), len(X[0])
    walks = list(product(I, repeat=n))
    shifted = [[X[(i+origin[0]) % m][(j+origin[1]) % n] for j in range(n)]
               for i in range(m)]
    s, p, k = zip(*(tuple(zip(*col)) for col in shifted))

    def weights(u, v, q):
        return [M[u[j], v[j]][q[j]][q[(j+1) % n]] for j in range(n)]

    def count(u, v):
        return sum(prod(weights(u, v, q)) for q in walks)

    key = 0
    for i, u in enumerate(s):
        v = s[(i+1) % m]
        assert all(0 <= j < b for j, b in zip(k[i], weights(u, v, p[i])))
        key *= count(u, v)
        for q in walks:
            w = weights(u, v, q)
            if q[0] < p[i][0]:
                key += prod(w)
            if q[0] != p[i][0]:
                continue
            for j in range(n):
                # Count completions whose first different vertex or edge is smaller.
                r = (j+1) % n
                if q[r] != p[i][r]:
                    if q[r] < p[i][r]:
                        key += prod(w[j:])
                    break
                key += k[i][j]*prod(w[j+1:])
    diag = {u: count(u, u) for u in walks}
    assert sum(diag.values()) == N**n
    out = [[0]*n for _ in range(m)]
    for i in reversed(range(m)):
        key, r = divmod(key, diag[s[i]])
        r += sum(diag[u] for u in walks if u < s[i])
        for j in range(n):
            digit = (r // N**(j if reverse else n-j-1)) % N
            out[(i+origin[0]) % m][(j+origin[1]) % n] = digit
    assert key == 0
    return out


def reference_phi(X, Y):
    """Read only the proposed window of each output site."""
    w, h = len(X), len(X[0])
    m = [gcd(*row) for row in G]
    n = [G[0][j]//m[0] for j in D]

    @cache
    def gap(i, j):
        s, p, k = X[i % w][j % h]
        u, b, l = Y[i % w][j % h]
        t = X[(i+1) % w][j % h][0]
        v = Y[(i+1) % w][j % h][0]
        q = X[i % w][(j+1) % h][1]
        d = Y[i % w][(j+1) % h][1]
        assert 0 <= k < M[s, t][p][q] and 0 <= l < M[u, v][b][d]
        A, r, z = V[s, t, u, v], 4*p+b, 4*q+d
        index = k*M[u, v][b][d]+l
        offset = 0
        for e in D:
            end = offset + A[r][e]*U[e][z]
            if index < end:
                left, right = divmod(index-offset, U[e][z])
                return r, e, left, right, A, E[t, v]
            offset = end
        raise AssertionError("joint rank outside product")

    def pair(i, j):
        r, end, left, _, A, B = gap(i, j)
        _, start, _, right, _, _ = gap(i, j-1)
        idx = sum(U[start][k]*A[k][end] for k in range(r)) + right*A[r][end]+left
        return start, end, *divmod(idx, B[start % 4][end % 4])

    def edge(i, j):
        a, c, f, _ = pair(i, j)
        b, d, _, g = pair(i-1, j)
        x, y = 4*(a//4)+b%4, 4*(c//4)+d%4
        label = X[i % w][j % h][0], Y[i % w][j % h][0]
        value = sum(C[z][a//4][c//4]*E[z][b%4][d%4] for z in C if z < label)
        value += f*E[label][b%4][d%4]+g
        assert 0 <= value < G[x][y]
        return x, *divmod(value, n[y])

    def site(i, j):
        x, out, _ = edge(i, j)
        _, _, inc = edge(i, j-1)
        value = sum(G[k][k] for k in range(x)) + out*n[x]+inc
        return divmod(value, N)

    return tuple([[site(i, j)[k] for j in range(h)] for i in range(w)] for k in range(2))


def endpoints():
    from ca.local import split, join
    checked = 0
    for R in V.values():
        for A, B in [(R, U), (U, R)]:
            for p, q in product(D, repeat=2):
                start = 0
                for k in D:
                    x, y = A[p][k], B[k][q]
                    stop = start + x*y
                    for pos, a, b in [(start, 0, 0), (stop-1, x-1, y-1)]:
                        assert split(A, B, p, q, pos) == (k, a, b)
                        assert join(A, B, p, q, k, a, b) == pos
                        checked += 1
                    start = stop
    print("Intermediate endpoints checked", checked)


def grids():
    from ca.local import phi, unphi
    from ca.globalwall import encode, decode
    for w, h in [(1, 1), (1, 3), (3, 1), (2, 2), (5, 3), (6, 7)]:
        for mode in range(3):
            x, y = (sheet(w, h, mode) for _ in range(2))
            a, b = ([[rng.randrange(N) for _ in range(h)] for _ in range(w)]
                    for _ in range(2))
            assert phi(x, y) == reference_phi(x, y)
            assert reference_phi(*unphi(a, b)) == (a, b)
            if h <= 3:
                for opts in [((0, 0), False), ((w//2, h//3), True), ((w-1, h-1), False)]:
                    assert encode(x, *opts) == reference_rank(x, *opts)
                    assert reference_rank(decode(a, *opts), *opts) == a


def locality():
    from ca.local import phi, unphi
    L = 7
    for x, y in [(0, 0), (3, 2), (6, 6)]:
        for reverse in (True, False):
            operation = unphi if reverse else phi
            dx, dy = (range(2), range(3)) if reverse else (range(-1, 2), range(-2, 2))
            window = {((x+i) % L, (y+j) % L) for i, j in product(dx, dy)}
            planes = []
            for copy in range(2):
                if reverse:
                    a, b = ([[rng.randrange(N) for j in range(L)] for i in range(L)]
                            for _ in range(2))
                else:
                    a, b = sheet(L, L, 2), sheet(L, L, 0)
                    # Preserve just the labels and vertices that test retained edges.
                    for i, j in window:
                        for u, v in [((i+1) % L, j), (i, (j+1) % L)]:
                            b[u][v] = (*a[u][v][:2], 0)
                for i, j in window:
                    b[i][j] = a[i][j]
                planes.append((a, b))
            c, d = [operation(*pair) for pair in zip(*planes)]
            assert all(u[x][y] == v[x][y] for u, v in zip(c, d))


def bulk():
    from ca.bulk import F, T, ballistic
    n = 5
    x = [sheet(2, 3, 2) for _ in range(n)]
    y = [sheet(2, 3, 2) for _ in range(n)]
    r = [[[rng.randrange(N) for j in range(3)] for i in range(2)] for _ in range(n)]
    w = list(map(reference_phi, x, y))
    full = [(*pair, s) for pair, s in zip(w, r)]
    f = list(map(reference_phi, x, y[1:]+y[:1]))
    t = [(f[z-1][0], f[z][1]) for z in range(n)]
    b = [(*f[z], r[z-1]) for z in range(n)]
    for rule, inp, out in [(F, w, f), (T, w, t), (ballistic, full, b)]:
        assert rule(inp) == out
        assert rule(out, inverse=True) == inp


def slab():
    from ca.slab import step
    for name in ('rank', 'reorder', 'joint', 'identity', 'shift'):
        def encode(z):
            if name == 'joint':
                return reference_phi(*z)
            if name == 'identity':
                return z
            if name == 'shift':
                return (z[0][-1:]+z[0][:-1],)
            return (reference_rank(z[0], (1, 1), True) if name == 'reorder'
                    else reference_rank(z[0]),)

        def plane(full=False):
            if full or name in ('identity', 'shift'):
                return tuple([[rng.randrange(N) for _ in range(3)] for _ in range(3)]
                             for _ in range(1+(name == 'joint')))
            return tuple(sheet(3, 3, 2) for _ in range(1+(name == 'joint')))

        for H in (1, 4):
            x = [plane() for _ in range(H)]
            y = [plane() for _ in range(H)]
            r = [plane(True) for _ in range(H)]
            cycle = r + list(map(encode, reversed(y)))
            for back in (False, True):
                state = x, y, r
                for k in range(1, 2*H+1):
                    state = step(name, state, back)
                    X, Y, R = state
                    first = k if back else -k
                    assert X == x
                    assert R + list(map(encode, reversed(Y))) == cycle[first:]+cycle[:first]
                assert state == (x, y, r)


def observations():
    def read(name):
        return json.loads(Path('results', name+'.json').read_text())
    q = read('bulk')['quench']
    d, u = [[list(map(lambda b: int(b, 16), r)) for r in q[key+'_hex']] for key in 'du']
    sample = []
    for t in range(16):
        for z in range(64):
            assert d[t][z] == d[0][(z+t) % 64] and u[t][z] == u[0][(z-t) % 64]
            down, up = d[t][z].bit_count()/64, u[t][z].bit_count()/64
            current = up-d[t][(z+1) % 64].bit_count()/64
            assert [q[k][t][z] for k in 'dunj'] == [down, up, down+up, current]
        sample.extend(((u[t][31] >> l) & 1)-((d[t][32] >> l) & 1) for l in range(64))
    junction = q['junction']
    assert junction['mean'] == sum(sample)/len(sample)
    assert junction['counts'] == {str(k): sample.count(k) for k in (-1, 0, 1)}

    def sites(masks, L):
        return {divmod(j, L) for m in masks for j in range(L*L) if (int(m, 16) >> j) & 1}

    def dist(p, q, L):
        return max(min((a-b) % L, (b-a) % L) for a, b in zip(p, q))

    for r in read('slab'):
        assert r['reversed']
        for t, item in enumerate(r['history']):
            changed = sites(item['masks'], 16)
            assert (item['channel'], item['height']) == (('y', 3-t) if t <= 3 else ('r', t-4))
            assert len(changed) == item['changed']
            assert max(dist(p, (8, 8), 16) for p in changed) == item['reach']

    if Path("results/sensitivity.json").exists():
        extra = read("sensitivity")
        assert len(extra['factorial']) == 75
        for r in extra["factorial"] + extra["search"]:
            L = r["L"]
            dst = sites(r["masks"], L)
            assert len(dst) == r["changed"]
            assert max(dist(r["site"], q, L) for q in dst) == r["reach"]
            if r.get("origin") == "joint":
                assert r["reach"] <= 2
        for L, inverse in product((4, 8, 16, 32, 64), (True, False)):
            seq = [r for r in extra["search"] if (r["L"], r["inverse"]) == (L, inverse)]
            assert seq[0]["site"] == [L-1, L-1]
            assert seq[-1]["reach"] == L//2
            for a, b in zip(seq, seq[1:]):
                i, j = a["site"]
                assert a["reach"] < L//2
                j += a["reach"]-L//2
                assert b["site"] == ([i-1, L-1] if j < 0 else [i, j])
    rows = list(map(json.loads, Path('results/cases.jsonl').read_text().splitlines()))
    assert len(rows) == 1260
    for r in rows:
        L, c = r['L'], tuple(r['anchor'])
        src, dst = sites(r['sources'], L), sites(r['outputs'], L)
        assert len(dst) == r['changed']
        if r['mode'] == 'paired':
            nearest = min(dist(c, p, L) for p in src)
            assert nearest > L//4
            assert r['radius'] == (nearest if c in dst else None)
        else:
            assert src == {c}
            assert r['radius'] == max(dist(c, p, L) for p in dst)
    from math import isclose, sqrt
    table = {}
    for s in read('summary'):
        sample = [r for r in rows if all(r[k] == s[k] for k in ('L', 'wall', 'direction'))]
        rand = [r['radius'] for r in sample if r['mode'] == 'random']
        probes = [r['radius'] for r in sample if r['mode'] == 'paired']
        assert s['paired_probe_hits'] == sum(p is not None for p in probes)
        assert s['running_max'] == [max(rand[:k+1]) for k in range(len(rand))]
        assert max(r['radius'] for r in sample if r['mode'] != 'paired') == s['maximum']
        n, k = len(rand), rand.count(s['maximum'])
        assert n == s['random_n'] and k == s['random_at_upper']
        z = 1.95996398454
        midpoint = (k+z**2/2)/(n+z**2)
        half = z*sqrt(k*(n-k)/n+z**2/4)/(n+z**2)
        assert all(isclose(a, b, abs_tol=1e-12) for a, b in
                   zip((midpoint-half, midpoint+half), s['wilson95'], strict=True))
        table[s['L'], s['wall'], s['direction']] = (n, k, sum(p is not None for p in probes))
    for line, L in zip(Path('paper/trials.tex').read_text().splitlines(), (4, 8, 16, 32, 64), strict=True):
        cells = [int(v) for v in line.rstrip(chr(92)).replace('&', ' ').replace('/', ' ').split()]
        expected = [L, table[L, 'joint', 'forward'][0]]
        for w, column in [('rank', 1), ('reorder', 1), ('joint', 1), ('rank', 2)]:
            expected.extend(table[L, w, d][column] for d in ('forward', 'inverse'))
        assert cells == expected


if __name__ == '__main__':
    rng = Random(7919)
    M, C, E, U, V, H, G = data()
    from ca import algebra as A
    assert (M, C, E, U, V, H, G) == (A.M, A.C, A.E, A.U0, A.V, A.H, A.G)
    from argparse import ArgumentParser
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--endpoints", action="store_true", help="test every intermediate interval")
    if cli.parse_args().endpoints:
        endpoints()
    grids()
    locality()
    bulk()
    slab()
    observations()
    print("Independent reference checks passed")
