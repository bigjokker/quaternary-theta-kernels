"""Exact finite tests for Computations 6.56, 6.60 and 6.95.

All inputs are below. The first check covers the five-genus range of
6.56. Three of these genera recur among the five in 6.95.
At (13,43) we check the 49 targets of Computation 6.60 separately.
The class order is local to this program. Run with NumPy and SymPy.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
import numpy as np
import sympy as sy
from sympy.matrices.normalforms import hermite_normal_form

# Auxiliary primes at each genus, including d only where tested in 6.56.
FIRST = {
    (5, 11): (3, 7, 5),
    (5, 19): (3, 7, 11, 5),
    (29, 7): (3, 5),
    (37, 3): (5, 7),
    (13, 3): (5, 7, 13),
}
ALL = {(13, 3): 2, (5, 11): 4, (29, 7): 8, (73, 3): 8, (17, 19): 26}


def sym(a, p):
    if p == 2:
        return 0 if a % 2 == 0 else (1 if a % 8 in (1, 7) else -1)
    t = pow(int(a), int((p - 1) // 2), int(p))
    return -1 if t > 1 else t


def val(a, p):
    k = 0
    while a % p == 0:
        a //= p
        k += 1
    return k


def fundamental_part(D):
    D1 = D
    for p, k in sy.factorint(D).items():
        for _ in range(k // 2):
            if (D1 // p**2) % 4 in (0, 3):
                D1 //= p**2
    f = isqrt(D // D1)
    assert f * f * D1 == D
    assert D1 % 4 in (0, 3) and (D1 % 4 == 3 or (D1 // 4) % 4 in (1, 2))
    assert all(e == 1 for e in sy.factorint(D1 if D1 % 4 else D1 // 4).values())
    return D1, f


def vectors(g, bound):
    # exact bounds by successive Schur-complement elimination
    mat = sy.Matrix(g.tolist())
    coeff = []
    for k in range(4):
        den = int(sy.ilcm(*[v.q for v in mat], 1))
        a = np.array((mat * den).tolist(), dtype=np.int64)
        coeff.append((a, den))
        mat = mat[1:, 1:] - mat[1:, 0] * mat[0, 1:] / mat[0, 0]

    def enumerate_tail(k, tail):
        if k < 0:
            if any(tail) and next(v for v in tail if v) != abs(next(v for v in tail if v)):
                return
            if any(tail):
                yield tail
            return
        a, den = coeff[k]
        A = int(a[0, 0])
        B = sum(int(a[0, i + 1]) * x for i, x in enumerate(tail))
        C = (
            sum(
                int(a[i + 1, j + 1]) * x * y
                for i, x in enumerate(tail)
                for j, y in enumerate(tail)
            )
            - bound * den
        )
        width = isqrt(B * B - A * C)
        for x in range(-((B + width) // A), (width - B) // A + 1):
            yield from enumerate_tail(k - 1, [x] + tail)

    V = np.array(list(enumerate_tail(3, [])), np.int64)
    # This bounds all pairings by 16 * 300 * 1000^2.
    assert np.max(abs(V)) < 1000
    norms = np.sum(V * (V @ g), axis=1)
    ix = norms.argsort()
    assert all(norms > 0) and all(norms <= bound) and all(norms % 2 == 0)
    return V[ix], norms[ix]


def lines(g, p):
    q = lambda z: int(z @ g @ z) // 2
    for k in range(4):
        for v in product(range(p), repeat=3 - k):
            z = np.array((0,) * k + (1,) + v, dtype=np.int64)
            if q(z) % p == 0:
                yield z


def reduce_basis(g):
    # Carry out basis changes with unbounded integers.
    g = g.astype(object)
    while True:
        indices = np.argsort(g.diagonal(), kind="stable")
        g = g[indices, :][:, indices]
        done = True
        for j in range(1, 4):
            for i in range(j):
                if 2 * abs(g[i, j]) <= g[i, i]:
                    continue
                c = (2 * g[i, j] + g[i, i]) // (2 * g[i, i])
                g[:, j] -= c * g[:, i]
                g[j, :] -= c * g[i, :]
                done = False
        if done:
            assert abs(g).max() < 300
            return g.astype(np.int64)


def sub(g, cols, k):
    H = hermite_normal_form(sy.Matrix(np.column_stack(cols).tolist()))
    # In these fixed genera the raw basis product and size reductions
    # are small. Evaluate the raw product in unbounded integers.
    h = np.array((H.T * sy.Matrix(g.tolist()) * H).tolist(), dtype=np.int64)
    assert abs(h).max() < 10**9
    assert np.all(h % k == 0)
    return reduce_basis(h // k)


def neighbors(g, p):
    I = np.eye(4, dtype=np.int64)
    X = np.array(list(lines(g, p)))
    split = len(X) == (p + 1) ** 2
    assert split or len(X) == p**2 + 1
    ortho = (X @ g @ X.T) % p == 0 if split else np.zeros((0, 0), bool)
    family = set()
    for i, j in zip(*np.nonzero(np.triu(ortho, 1))):
        E = tuple(np.where(ortho[i] & ortho[j])[0])
        if E in family:
            continue
        family.add(E)
        yield "M", sub(g, [p * I, X[i], X[j]], p)
    assert len(family) == (2 * (p + 1) if split else 0)
    for x in X:
        b = x @ g
        i = int(np.nonzero(b % p)[0][0])
        u = pow(int(b[i]), -1, p)
        z = x + p * ((-(b @ x // (2 * p)) * u) % p) * I[i]
        assert z @ g @ z % (2 * p**2) == 0
        Y = [I[j] + ((-b[j] * u) % p) * I[i] for j in range(4) if j != i]
        yield "A", sub(g, [p * p * I[i], p * np.array(Y).T, z], p * p)


def isometries(g, W, one=False):
    # enumerate images of basis of g in target with short vector lists W
    B = []

    def it(i):
        if i == 4:
            yield 1
            return
        for x, gx in W[g[i, i]]:
            if all(b @ x == g[j, i] for j, b in enumerate(B)):
                B.append(gx)
                yield from it(i + 1)
                B.pop()

    return next(it(0), 0) if one else sum(it(0))


def register(g, reps, seen):
    # Classify by norm counts through 12, then test for exact isometry.
    key = tuple(g.flatten())
    if key in seen:
        return seen[key]
    assert abs(g).max() < 300 and np.array_equal(g, g.T)
    bound = max(24, int(g.diagonal().max()))
    V, N = vectors(g, bound)
    sig = tuple(np.bincount(N, minlength=25)[:25])
    W = defaultdict(list)
    for v, n in zip(V, N):
        W[n].append((v, v @ g))
        W[n].append((-v, -v @ g))
    for i, (h, s, B, Z, au) in enumerate(reps):
        if s != sig:
            continue
        if isometries(g, Z, True) if bound <= B else isometries(h, W, True):
            seen[key] = i
            return i
    i = len(reps)
    seen[key] = i
    reps.append((g, sig, bound, W, isometries(g, W)))
    return i


def direct(g, B):
    # For a reduced pair the bilinear lengths satisfy 2|b| <= a <= c.
    # We take one of each pair of opposite vectors. Generic planes
    # contribute one such ordered pair, a reduced-boundary plane two,
    # and a hexagonal plane six. Accumulate six times the count.
    V, N = vectors(g, (B + 1) // 2)
    out = np.zeros(B + 1, np.int64)
    for x, a in zip(V, N):
        if 3 * a * a > 4 * B:
            break
        lo = N.searchsorted(a)
        hi = N.searchsorted((B + a * a // 4) // a, side="right")
        c = N[lo:hi]
        b = abs(V[lo:hi] @ (g @ x))
        D = a * c - b * b
        sel = (2 * b <= a) & (D <= B)
        z = (c[sel] == a).astype(int)
        y = (2 * b[sel] == a).astype(int)
        mult = 1 + z + y + 3 * z * y
        np.add.at(out, D[sel], 6 // mult)
    assert np.all(out % 6 == 0)
    return out // 6


def radical(g, p):
    A = g.copy() % p
    n = 0
    piv = []
    for i in range(4):
        for j in range(n, 4):
            if not A[j, i]:
                continue
            A[[n, j]] = A[[j, n]]
            A[n] = (A[n] * pow(int(A[n, i]), -1, p)) % p
            for k in range(4):
                if k != n:
                    A[k] = (A[k] - A[k, i] * A[n]) % p
            n += 1
            piv.append(i)
            break
    for i in range(4):
        if i not in piv:
            v = np.eye(4, dtype=np.int64)[i]
            v[piv] = (-A[:n, i]) % p
            assert np.all(g @ v % p == 0)
            yield v


def ops(g, d, r):
    I = np.eye(4, dtype=np.int64)
    J = list(radical(g, r))
    assert len(J) == 2
    yield "J", sub(g, [r * I, *J], r)
    (z,) = radical(g, d)
    U = np.delete(I, np.nonzero(z)[0][0], axis=0)
    # quotient by the radical
    Q = U @ g @ U.T
    V = np.vstack(
        (
            np.column_stack(
                (
                    np.ones(d * d, dtype=int),
                    np.repeat(np.arange(d), d),
                    np.tile(np.arange(d), d),
                )
            ),
            np.column_stack((np.zeros(d, dtype=int), np.ones(d, dtype=int), np.arange(d))),
            [0, 0, 1],
        )
    )
    T = V[(np.sum(V * (V @ Q), axis=1) % d) == 0]
    assert len(T) == d + 1
    for t in T:
        yield "Md", sub(g, [d * I, z, t @ U], d)
    # At bound 700 a good prime with p^2 times a seed of at least
    # 3 is at most 13. The other test uses its own prime list.
    if (d, r) == (13, 43):
        primes = (2, 3)
    elif (d, r) in ALL:
        primes = sy.primerange(2, 16)
    else:
        primes = FIRST[d, r]
    for p in primes:
        if d * r % p:
            for name, h in neighbors(g, p):
                yield (p, name), h


def assemble(d, r):
    seed = np.array(
        [[2 * d, d, 0, 0], [d, (d + r) // 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, (r + 1) // 2]],
        dtype=np.int64,
    )
    seen = {}
    reps = []
    register(reduce_basis(seed), reps, seen)
    rows = []
    for g, *_ in reps:
        row = Counter()
        for name, h in ops(g, d, r):
            j = register(h, reps, seen)
            row[name, j] += 1
        rows.append(row)
    h = len(reps)
    den = [z[-1] for z in reps]
    assert all(sy.Matrix(g.tolist()).det() == d * r * r for g, *_ in reps)
    mass = sum(F(1, k) for k in den)
    expected = F((r - 1) ** 2 * sum(sym(i, d) * i**2 for i in range(1, d)), 16 * 24 * d)
    assert mass == expected, (h, mass, expected)
    print("genus", d, r, "h", h, "mass", mass, flush=True)
    T = lambda n: np.array([[row[n, j] for j in range(h)] for row in rows], dtype=np.int64)
    mats = {n: T(n) for n in set(n for row in rows for n, j in row)}
    for name, m in mats.items():
        if isinstance(name, tuple):
            prime, kind = name
            e = sym(d, prime)
            degree = prime**2 + 1 + prime * (1 + e) if kind == "A" else 2 * (prime + 1)
            assert all(m.sum(axis=1) == degree)
    for m in mats.values():
        assert np.all(m * den == (m * den).T)
        for n in mats.values():
            assert np.all(m @ n == n @ m)
    if (d, r) in ALL:
        assert h == ALL[d, r]
    # J is the involution at r. Md counts the d+1 isotropic planes.
    identity = np.eye(h, dtype=np.int64)
    assert np.array_equal(mats["J"] @ mats["J"], identity)
    assert np.all(mats["Md"].sum(axis=1) == d + 1)
    # Use Python integers when multiplying operators or count vectors.
    return {k: v.astype(object) for k, v in mats.items()}, [g for g, *_ in reps]


def first_powers(d, r, mat, N, stats):
    """Corollary 6.54 on arbitrary seeds, including nonfundamental ones."""
    I = np.eye(N.shape[1], dtype=object)

    def factor(p, D, sign):
        c = sign * sym(-D, p)
        if p == d:
            M = mat["Md"]
            return M @ M - c * M
        return mat[p, "A"] - c * mat.get((p, "M"), 0) + (p + sym(d, p) * c * c) * I

    for D in range(3, 1601):
        if D % 4 not in (0, 3):
            continue
        primes = [
            p for p in FIRST[d, r] if D % (p if p == d else p * p) and p * p * D <= 1600
        ]
        pairs = [(p, 1) for p in primes] + list(combinations(primes, 2))
        for p, q in pairs:
            target = D * (p * q) ** 2
            if target > 1600:
                continue
            name = ("d" if p == d else "p") if q == 1 else ("dp" if d in (p, q) else "pq")

            def predict(sign):
                a = factor(p, D, sign)
                if q != 1:
                    b = factor(q, D, sign)
                    assert np.array_equal(a @ b, b @ a)
                    a = a @ b
                return a @ N[D]

            assert np.array_equal(predict(1), N[target]), (d, r, D, p, q)
            stats[name, "cases"] += 1
            if np.any(N[D]):
                stats[name, "nonzero"] += 1
                if fundamental_part(D)[1] > 1:
                    stats[name, "nonfundamental"] += 1
            stats[name, "sign"] += int(not np.array_equal(predict(-1), N[target]))


def all_determinants(d, r, mat, N):
    """Apply Theorem 6.94 in both orders, then test five wrong formulas."""
    I = np.eye(N.shape[1], dtype=object)
    J, Md = mat["J"], mat["Md"]

    def V(a, c):
        # Recurrence at d, before the involution for an odd exponent.
        q = [I, Md - c * I]
        for _ in range(2, a + 1):
            q.append(Md @ q[-1] - d * q[-2])
        return sum(d**i * q[a - 2 * i] for i in range(1 + a // 2))

    def U(p, k, c, e):
        # The inert and split recurrences of Remark 6.73(1) also apply at 2.
        A = mat[p, "A"]
        M = mat.get((p, "M"), I * 0)
        b = [I]
        if e == -1:
            b.append(A + (p - c * c) * I)
            for i in range(2, k + 1):
                b.append(
                    (A + p * I) @ (b[-1] - p * b[-2]) + (p**3 * b[-3] if i >= 3 else 0)
                )
        else:
            b.append(A - c * M + (p + c * c) * I)
            for i in range(2, k + 1):
                u = A @ b[-1] - p * (M @ M - 2 * A - 2 * p * I) @ b[-2]
                u += p * c * c * I if i == 2 else p * p * A @ b[-3]
                if i >= 4:
                    u -= p**4 * b[-4]
                b.append(u)
        return b[k]

    stats = Counter()
    for D in range(3, 701):
        if D % 4 not in (0, 3):
            continue
        D1, f = fundamental_part(D)
        s = D1 // d if D1 % d == 0 else D1
        a = val(D, d)
        b = val(f, r)
        ns = N[s]
        for mut in ("base", "scalar r", "no dagger", "-c d", "-c good", "flip e at 2"):
            v = ns
            for p, k in sy.factorint(f).items():
                if p in (d, r):
                    continue
                c = sym(-s, p) * (-1 if mut == "-c good" else 1)
                e = sym(d, p) * (-1 if mut == "flip e at 2" and p == 2 else 1)
                v = U(p, k, c, e) @ v
            c = sym(-s, d) * (-1 if mut == "-c d" else 1)
            v = V(a, c) @ v
            if a % 2 and mut != "no dagger":
                v = J @ v
            S = lambda n: sum(r**i for i in range(n + 1))
            v = (
                S(b) * I + (S(b - 1) * (I if mut == "scalar r" else J) if D1 % r else 0)
            ) @ v
            if mut == "base":
                assert np.all(v == N[D]), (D, v, N[D])
                reverse = (S(b) * I + (S(b - 1) * J if D1 % r else 0)) @ ns
                if a % 2:
                    reverse = J @ reverse
                reverse = V(a, c) @ reverse
                for p, k in reversed(list(sy.factorint(f).items())):
                    if p in (d, r):
                        continue
                    reverse = U(p, k, sym(-s, p), sym(d, p)) @ reverse
                assert np.all(reverse == v)
                stats["cases"] += 1
                if np.any(v):
                    stats["nonzero"] += 1
                    if f > 1:
                        stats["nonzero f>1"] += 1
            else:
                stats[mut] += int(np.any(v != N[D]))

    return stats


def level_43():
    """The weighted count vanishes even for the 25 nonempty targets."""
    mat, reps = assemble(13, 43)
    assert len(reps) == 55
    A = sy.Matrix(mat[3, "A"].tolist())
    J = sy.Matrix(mat["J"].tolist())
    # At 3, split in Q(sqrt(13)), the eigenvalue is a_3(43a)^2.
    # check_signs.py verifies a_3(43a) = -2. By self-adjointness
    # the left eigenvector includes the reciprocal automorphism orders.
    basis = (A.T - 4 * sy.eye(55)).nullspace()
    assert len(basis) == 1
    v = basis[0]
    assert A.T * v == 4 * v and J.T * v == -v and any(v)
    counts = np.array([direct(g, 2150) for g in reps], dtype=object)
    targets = [43 * t for t in range(1, 51) if t % 43]
    nonempty = 0
    for D in targets:
        n = sy.Matrix(counts[:, D].tolist())
        assert J * n == n and (v.T * n)[0] == 0
        assert any(n) == (D % 4 in (0, 3))
        nonempty += int(any(n))
    assert len(targets) == 49 and nonempty == 25
    print("6.60 passed. All 49 weighted counts vanish, including 25 nonempty targets.")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions, omit -O")
    first = Counter()
    total = Counter()
    for d, r in dict.fromkeys([*ALL, *FIRST]):
        mat, reps = assemble(d, r)
        limit = 1600 if (d, r) in FIRST else 700
        N = np.array([direct(g, limit) for g in reps], dtype=object).T
        if (d, r) in FIRST:
            first_powers(d, r, mat, N, first)
        if (d, r) in ALL:
            total += all_determinants(d, r, mat, N)

    for kind, n, z, bad in [
        ("p", 403, 236, 27),
        ("d", 56, 33, 33),
        ("pq", 5, 3, 2),
        ("dp", 6, 4, 4),
    ]:
        assert (first[kind, "cases"], first[kind, "nonzero"], first[kind, "sign"]) == (
            n,
            z,
            bad,
        )
    assert first["p", "nonfundamental"] == 82 and first["d", "nonfundamental"] == 13
    print("6.56 passed. 470 cases, 66 cases detect the reversed signs.")
    expected = {
        "cases": 1750,
        "nonzero": 1015,
        "nonzero f>1": 403,
        "scalar r": 34,
        "no dagger": 53,
        "-c d": 78,
        "-c good": 80,
        "flip e at 2": 197,
    }
    assert dict(total) == expected, dict(total)
    print("6.95 passed.", dict(total))
    level_43()


if __name__ == "__main__":
    main()
