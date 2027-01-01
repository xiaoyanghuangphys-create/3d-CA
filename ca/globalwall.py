"""Exact one-sheet wall on an m by n torus, with a marked origin.

The outer list is the column index i, the inner list the row index j.
Both cycles run forward from the origin. Ranks start at zero. Earlier
columns, earlier labels and earlier output digits are more significant.
With reverse=True only the n output digits in each marked column are
reversed. Results are always returned in physical coordinates.

All public arguments and results use ordinary integers. Internally, GMP
accelerates products whose bit length can exceed one million. Bounded
caches reuse counts across local edits without tabulating all paths.
"""
from functools import lru_cache
from math import gcd

try:
    from gmpy2 import mpz
except ImportError:
    mpz = int

from .algebra import H, LAM, M

_L = mpz(LAM)
_I = tuple(tuple(mpz(i == j) for j in range(4)) for i in range(4))
_A = {st: tuple(tuple(map(mpz, row)) for row in mat) for st, mat in M.items()}


def _dot(x, y):
    return x[0]*y[0] + x[1]*y[1] + x[2]*y[2] + x[3]*y[3]


def _apply(a, v):
    return tuple(_dot(row, v) for row in a)


@lru_cache(maxsize=1024)
def _product(u, v):
    """Ordered gap product, split at the midpoint for large integers."""
    if len(u) == 1:
        return _A[u[0], v[0]]
    if not u:
        return _I
    h = len(u) // 2
    left = _product(u[:h], v[:h])
    right = _product(u[h:], v[h:])
    cols = tuple(zip(*right))
    return tuple(_apply(cols, row) for row in left)


@lru_cache(maxsize=256)
def _starts(u, v):
    """The four diagonal counts also give the gap by summation."""
    full = _product(u, v)
    return tuple(full[i][i] for i in range(4))


@lru_cache(maxsize=128)
def _suffix(u, v, start):
    """Columns of suffix products, from the empty suffix to rows 1..n-1.

    Entry [n-1-j][q] counts ways back to start from q after taking edge j.
    One start suffices, so we only multiply matrices by a single vector.
    """
    columns = [_I[start]]
    for j in range(len(u) - 1, 0, -1):
        columns.append(_apply(_A[u[j], v[j]], columns[-1]))
    return tuple(columns)


def _check(values, bound):
    if not values or any(not isinstance(x, int) or not 0 <= x < bound for x in values):
        raise ValueError(f"expected a nonempty sequence of integers in [0, {bound})")


def _words(u, v):
    _check(u, 4)
    _check(v, 4)
    if len(u) != len(v):
        raise ValueError("column lengths differ")
    return tuple(u), tuple(v)


def gap(u, v):
    """Count periodic paths between marked label words u and v."""
    return int(sum(_starts(*_words(u, v))))


def _rank_path(u, v, p, k):
    # Closed walks sort first by starting vertex, then by the next vertex
    # and parallel-edge index at each step. The last step must return to p0.
    counts = _starts(u, v)
    start = p[0]
    r = sum(counts[:start])
    for j, f in enumerate(reversed(_suffix(u, v, start))):
        row = _A[u[j], v[j]][p[j]]
        q = p[(j + 1) % len(u)]
        if not isinstance(k[j], int) or not 0 <= k[j] < row[q]:
            raise ValueError(f"illegal edge at marked row {j}")
        r += sum(row[t] * f[t] for t in range(q)) + k[j] * f[q]
    return r, sum(counts)


def rank_path(u, v, p, k):
    """Return (path rank, Z) for vertex and edge sequences p,k.

    The sort key is (p0, p1, k0, p2, k1, ..., p0, k_last), including
    the forced return to p0. Length-one cycles use (p0, p0, k0).
    """
    u, v = _words(u, v)
    _check(p, 4)
    if len(p) != len(u) or len(k) != len(u):
        raise ValueError("path and word lengths differ")
    r, z = _rank_path(u, v, p, k)
    return int(r), int(z)


def _unrank_path(u, v, r):
    for start, count in enumerate(_starts(u, v)):
        if r < count:
            break
        r -= count
    else:
        raise ValueError("path rank exceeds gap")

    p, k = [], []
    cur = start
    for j, f in enumerate(reversed(_suffix(u, v, start))):
        p.append(cur)
        row = _A[u[j], v[j]][cur]
        for q in range(4):
            block = row[q] * f[q]
            if r < block:
                index, r = divmod(r, f[q])
                k.append(int(index))
                cur = q
                break
            r -= block
        else:
            raise AssertionError("empty continuation")
    assert cur == start and r == 0
    return p, k


def unrank_path(u, v, rank):
    """Invert rank_path, returning lists of vertices and edge indices."""
    u, v = _words(u, v)
    if not isinstance(rank, int) or rank < 0:
        raise ValueError("invalid path rank")
    return _unrank_path(u, v, mpz(rank))


# H = c b^T. For a prefix product P, a candidate letter s, and a
# remaining tail of length t >= 1, its whole block has size
#   tr(P M_ss H^t) = (b^T P)(M_ss c) lambda^(t-1).
# Maintain only the row b^T P until the last letter, which needs a trace.
_c = tuple(mpz(gcd(*row)) for row in H)
_b = tuple(mpz(x) // _c[0] for x in H[0])
assert all(_c[i]*_b[j] == H[i][j] for i in range(4) for j in range(4))
_D = tuple(_A[s, s] for s in range(4))
_DT = tuple(tuple(zip(*a)) for a in _D)
_Dc = tuple(_apply(a, _c) for a in _D)


def _last_count(prefix, s):
    return sum(_dot(row, col) for row, col in zip(prefix, _DT[s]))


@lru_cache(maxsize=256)
def _interval(u):
    """Offset and size for word u in lexicographic order."""
    row, offset = _b, mpz(0)
    for s in u[:-1]:
        # Horner's rule incorporates the powers of lambda in the block sizes.
        offset = offset*_L + sum(_dot(row, _Dc[a]) for a in range(s))
        row = _apply(_DT[s], row)
    prefix = _product(u[:-1], u[:-1])
    offset += sum(_last_count(prefix, a) for a in range(u[-1]))
    return offset, _last_count(prefix, u[-1])


def rank_word(u, d):
    """Return the rank of (word u, diagonal path rank d) in [0, lambda^n)."""
    _check(u, 4)
    offset, z = _interval(tuple(u))
    if not isinstance(d, int) or not 0 <= d < z:
        raise ValueError("invalid diagonal rank")
    return int(offset + d)


def _digits(rank, n):
    digits = [0] * n
    for j in reversed(range(n)):
        rank, d = divmod(rank, _L)
        digits[j] = int(d)
    if rank:
        raise ValueError("word rank too large")
    return digits


def _read_digits(digits):
    # Compare the visible part of the rank after dropping t-1 trailing
    # digits. All candidate boundaries are multiples of lambda^(t-1).
    u, row, r = [], _b, mpz(digits[0])
    for digit in digits[1:]:
        r = r*_L + digit
        for s in range(4):
            width = _dot(row, _Dc[s])
            if r < width:
                break
            r -= width
        else:
            raise AssertionError("prefix count mismatch")
        u.append(s)
        row = _apply(_DT[s], row)
    prefix = _product(tuple(u), tuple(u))
    for s in range(4):
        z = _last_count(prefix, s)
        if r < z:
            return (*u, s), r, z
        r -= z
    raise AssertionError("diagonal count mismatch")


def unrank_word(rank, n):
    """Recover (label list, diagonal rank) from a column rank of length n."""
    if not isinstance(rank, int) or rank < 0 or n < 1:
        raise ValueError("invalid rank or column length")
    u, d, _ = _read_digits(_digits(mpz(rank), n))
    return list(u), int(d)


def _pair_products(bases):
    products = [bases[j-1]*bases[j] for j in range(1, len(bases), 2)]
    if len(bases) % 2:
        products.append(bases[-1])
    return products


def _rebase(digits, source, target):
    """Preserve the integer rank, checking the cyclic product identity.

    Pair adjacent digits, each earlier digit scaled by the later radix.
    Store the analogous tree of target products, then split the rank from
    its root down. Unpaired final entries pass unchanged to the next level.
    """
    values = list(digits)
    radices = list(source)
    levels = [list(target)]
    while len(values) > 1:
        merged = [values[j-1]*radices[j] + values[j] for j in range(1, len(values), 2)]
        if len(values) % 2:
            merged.append(values[-1])
        values = merged
        radices = _pair_products(radices)
        levels.append(_pair_products(levels[-1]))
    if radices[0] != levels[-1][0]:
        raise AssertionError("cyclic gap product differs from diagonal product")
    for bases in reversed(levels[:-1]):
        split = []
        for j in range(1, len(bases), 2):
            split.extend(divmod(values[j//2], bases[j]))
        if len(bases) % 2:
            split.append(values[-1])
        values = split
    return values


def _shift(grid, origin):
    """Translate the origin to (0,0), preserving the two cycle directions."""
    if not grid or not grid[0] or any(len(col) != len(grid[0]) for col in grid):
        raise ValueError("expected a nonempty rectangular grid")
    x, y = origin
    m, n = len(grid), len(grid[0])
    return [[grid[(x+i) % m][(y+j) % n] for j in range(n)] for i in range(m)]


def encode(sheet, origin=(0, 0), reverse=False):
    """Rank a legal periodic sheet of (label, vertex, edge) into a full grid."""
    columns = [tuple(zip(*col, strict=True)) for col in _shift(sheet, origin)]
    words = [u for u, p, k in columns]
    for u, p, k in columns:
        _check(u, 4)
        _check(p, 4)
    paths = [_rank_path(u, words[(i+1) % len(words)], p, k)
             for i, (u, p, k) in enumerate(columns)]
    ranks, gaps = zip(*paths)
    offsets, diagonals = zip(*map(_interval, words))
    ds = _rebase(ranks, gaps, diagonals)
    output = [_digits(a + d, len(words[0])) for a, d in zip(offsets, ds)]
    if reverse:
        for col in output:
            col.reverse()
    return _shift(output, (-origin[0], -origin[1]))


def decode(register, origin=(0, 0), reverse=False):
    """Invert encode for the same marked origin and output digit ordering."""
    columns = _shift(register, origin)
    for col in columns:
        _check(col, LAM)
        if reverse:
            col.reverse()
    words, ds, diagonals = zip(*map(_read_digits, columns))
    pairs = list(zip(words, words[1:] + words[:1]))
    gaps = [sum(_starts(u, v)) for u, v in pairs]
    ranks = _rebase(ds, diagonals, gaps)
    output = []
    for (u, v), r in zip(pairs, ranks):
        p, k = _unrank_path(u, v, r)
        output.append(list(zip(u, p, k)))
    return _shift(output, (-origin[0], -origin[1]))
