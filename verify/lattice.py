"""lattice.py: exact tools for positive definite even lattices, in pure Python (no packages needed).

A lattice is given by its even Gram matrix G: integer, symmetric, positive definite, even diagonal.
The quadratic form is q(x) = x^T G x / 2 and the bilinear form is b(x, y) = x^T G y, so b(x, x) = 2 q(x).
Bounds use rational completion of squares and integer square roots.

Part of the replay package of "Sublattice counts on quaternary theta kernels and central values of
base-change L-functions".
"""
from fractions import Fraction as Fr
import math


# ---------------------------------------------------------------- linear algebra

def det(G):
    """Exact determinant of an integer matrix (Fraction elimination)."""
    n = len(G)
    A = [[Fr(x) for x in row] for row in G]
    s = Fr(1)
    for i in range(n):
        p = next((k for k in range(i, n) if A[k][i] != 0), None)
        if p is None:
            return 0
        if p != i:
            A[i], A[p] = A[p], A[i]
            s = -s
        s *= A[i][i]
        for k in range(i + 1, n):
            f = A[k][i] / A[i][i]
            if f:
                for j in range(i, n):
                    A[k][j] -= f * A[i][j]
    assert s.denominator == 1
    return int(s)


def gram_of(G, B):
    """Gram matrix (B_a^T G B_b) of the coordinate vectors in the list B."""
    n = len(G)
    GB = [[sum(G[i][k] * v[k] for k in range(n)) for i in range(n)] for v in B]
    return [[sum(u[i] * gv[i] for i in range(n)) for gv in GB] for u in B]


def nullspace(M):
    """Basis of the rational right kernel {v : M v = 0} of a matrix with Fraction or int entries."""
    rows = [[Fr(x) for x in row] for row in M]
    m, n = len(rows), len(rows[0])
    piv_cols, r = [], 0
    for c in range(n):
        p = next((k for k in range(r, m) if rows[k][c] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for k in range(m):
            if k != r and rows[k][c] != 0:
                f = rows[k][c]
                rows[k] = [a - f * b for a, b in zip(rows[k], rows[r])]
        piv_cols.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(n) if c not in piv_cols]
    basis = []
    for fcol in free:
        v = [Fr(0)] * n
        v[fcol] = Fr(1)
        for i, pc in enumerate(piv_cols):
            v[pc] = -rows[i][fcol]
        basis.append(v)
    return basis


def primitive(v):
    """Scale a rational vector to coprime integers, first nonzero entry positive."""
    den = 1
    for x in v:
        den = den * Fr(x).denominator // math.gcd(den, Fr(x).denominator)
    w = [int(Fr(x) * den) for x in v]
    g = 0
    for x in w:
        g = math.gcd(g, x)
    w = [x // g for x in w]
    first = next(x for x in w if x)
    return w if first > 0 else [-x for x in w]


def lattice_basis(vectors):
    """An echelon basis of the Z-span of integer vectors (column-wise Euclid)."""
    rows = [list(v) for v in vectors if any(v)]
    n = len(rows[0])
    basis = []
    for col in range(n):
        piv = [r for r in rows if r[col] != 0]
        rest = [r for r in rows if r[col] == 0]
        while len(piv) > 1:
            piv.sort(key=lambda r: abs(r[col]))
            a = piv[0]
            new = [a]
            for r in piv[1:]:
                m = r[col] // a[col]
                r2 = [r[t] - m * a[t] for t in range(n)]
                if r2[col] != 0:
                    new.append(r2)
                elif any(r2):
                    rest.append(r2)
            piv = new
        if piv:
            basis.append(piv[0])
        rows = rest
    return basis


# ---------------------------------------------------------------- reduction and enumeration

def lll(G):
    """LLL reduction (delta = 3/4) of a positive definite Gram matrix.
    Returns (G', B): the rows of B are the new basis in old coordinates, and G' = B G B^T."""
    n = len(G)
    B = [[int(i == j) for j in range(n)] for i in range(n)]

    def ip(u, v):
        return sum(u[i] * G[i][j] * v[j] for i in range(n) if u[i] for j in range(n) if v[j])

    def gso():
        mu = [[Fr(0)] * n for _ in range(n)]
        bs = [Fr(0)] * n
        for i in range(n):
            for j in range(i):
                mu[i][j] = (ip(B[i], B[j]) - sum(mu[j][t] * mu[i][t] * bs[t] for t in range(j))) / bs[j]
            # Keep the first denominator rational even when the sum is empty.
            bs[i] = Fr(ip(B[i], B[i])) - sum(mu[i][t] ** 2 * bs[t] for t in range(i))
        return mu, bs

    k = 1
    while k < n:
        mu, bs = gso()
        for j in range(k - 1, -1, -1):
            m = round(mu[k][j])
            if m:
                B[k] = [B[k][t] - m * B[j][t] for t in range(n)]
                mu, bs = gso()
        if bs[k] >= (Fr(3, 4) - mu[k][k - 1] ** 2) * bs[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return gram_of(G, B), B


def short_vectors(G, C):
    """Enumerate (x, x^t G x) with 0 < x^t G x <= C, including both signs."""
    if C<1:
        return []
    # Complete squares in order. Each term has the form weight * (m*x_i+h)^2.
    n=len(G)
    H=[[Fr(a) for a in row] for row in G]
    terms=[]
    for i in range(n):
        d=H[i][i]
        if d<=0:
            raise ValueError("positive definite Gram matrix required")
        tail=[a/d for a in H[i][i+1:]]
        m=math.lcm(*(a.denominator for a in tail))
        terms.append((d/(m*m),m,[(j,int(m*a)) for j,a in enumerate(tail,i+1) if a]))
        for j in range(i+1,n):
            for k in range(j,n):
                H[j][k]-=H[i][j]*H[i][k]/d
    scale=math.lcm(*(c.denominator for c,_,_ in terms))
    rows=[(int(c*scale),m,t) for c,m,t in terms]
    x=[0]*n
    out=[]
    def visit(i,rem):
        w,m,t=rows[i]
        h=sum(a*x[j] for j,a in t)
        bound=math.isqrt(rem//w)
        for a in range(-((bound+h)//m),(bound-h)//m+1):
            left=rem-w*(m*a+h)**2
            x[i]=a
            if i:
                visit(i-1,left)
            elif left<C*scale:
                out.append((tuple(x),C-left//scale))
    visit(n-1,C*scale)
    return out


def minimum(G):
    """The least x^T G x over x != 0."""
    C = min(G[i][i] for i in range(len(G)))
    return min(N for _, N in short_vectors(G, C))


def theta_counts(G, Nmax):
    """r[k] = #{x : x^T G x = 2k} for 0 <= k <= Nmax (so r[k] counts q(x) = k)."""
    r = [0] * (Nmax + 1)
    r[0] = 1
    for _, N in short_vectors(G, 2 * Nmax):
        r[N // 2] += 1
    return r


# ---------------------------------------------------------------- isometries

def isometries(G1, G2, limit=None):
    """Number of integer maps X with X^T G1 X = G2 (stops at limit). The columns of X are the images in
    L1 of the basis of L2. If det G1 = det G2, every such X is unimodular, so this counts isometries."""
    n = len(G2)
    C = max(G2[i][i] for i in range(n))
    byN = {}
    for x, N in short_vectors(G1, C):
        byN.setdefault(N, []).append(x)
    lists = []
    for j in range(n):
        lists.append([(x, [sum(G1[a][b] * x[b] for b in range(n)) for a in range(n)])
                      for x in byN.get(G2[j][j], [])])
    chosen = []
    count = 0

    def rec(j):
        nonlocal count
        if j == n:
            count += 1
            return limit is not None and count >= limit
        for x, gx in lists[j]:
            if all(sum(chosen[i][t] * gx[t] for t in range(n)) == G2[i][j] for i in range(j)):
                chosen.append(x)
                if rec(j + 1):
                    return True
                chosen.pop()
        return False

    rec(0)
    return count


def aut_order(G):
    """|O(L)|, the number of isometries of L onto itself (G should be reduced)."""
    return isometries(G, G)


def isometric(G1, G2):
    assert det(G1) == det(G2)
    return isometries(G1, G2, limit=1) > 0


# ---------------------------------------------------------------- neighbours and genus

def neighbours(G, p):
    """Gram matrices of all p-neighbours of L (p a prime not dividing det G; q integral).
    One neighbour per isotropic line of L/pL: L' = Z x/p + {y : b(x, y) = 0 mod p}, x chosen with
    q(x) = 0 mod p^2."""
    n = len(G)
    out = []
    seen = set()
    for idx in range(1, p ** n):
        x = [(idx // p ** k) % p for k in range(n)]
        first = next(t for t in x if t)
        if first != 1:
            continue                        # one vector per line: first nonzero coordinate 1
        qx = sum(x[a] * G[a][b] * x[b] for a in range(n) for b in range(n)) // 2
        if qx % p:
            continue
        key = tuple(x)
        if key in seen:
            continue
        seen.add(key)
        gx = [sum(G[a][b] * x[b] for b in range(n)) for a in range(n)]
        k = next(a for a in range(n) if gx[a] % p)
        # make q(x) = 0 mod p^2: x -> x + p y with b(x, y) = -q(x)/p mod p, y a multiple of e_k
        need = (-(qx // p)) * pow(gx[k], -1, p) % p
        x = [x[a] + (p * need if a == k else 0) for a in range(n)]
        gx = [sum(G[a][b] * x[b] for b in range(n)) for a in range(n)]
        assert sum(x[a] * gx[a] for a in range(n)) % (2 * p * p) == 0
        inv = pow(gx[k], -1, p)
        Lx = []
        for a in range(n):
            if a == k:
                Lx.append([p * int(t == k) for t in range(n)])
            else:
                c = gx[a] * inv % p
                Lx.append([int(t == a) - (c if t == k else 0) for t in range(n)])
        gens = [[p * t for t in v] for v in Lx] + [x]   # coordinates scaled by p
        Bs = lattice_basis(gens)
        assert len(Bs) == n
        Gp = gram_of(G, Bs)
        assert all(Gp[a][b] % (p * p) == 0 for a in range(n) for b in range(n))
        out.append([[Gp[a][b] // (p * p) for b in range(n)] for a in range(n)])
    return out


def invariant(G, Nmax=8):
    """Isometry invariant used to sort lattices before exact tests: the theta series to q = Nmax."""
    return tuple(theta_counts(G, Nmax))


def genus_by_neighbours(G0, p, Nmax=8):
    """Classes reached from L0 by p-neighbours, and the neighbour matrix T[i][j] = number of p-neighbours
    of L_i isometric to L_j. Completeness must be checked separately (mass formula)."""
    classes = [lll(G0)[0]]
    invs = [invariant(classes[0], Nmax)]
    T = {}
    i = 0
    while i < len(classes):
        row = {}
        for Gn in neighbours(classes[i], p):
            Gr = lll(Gn)[0]
            iv = invariant(Gr, Nmax)
            j = next((k for k in range(len(classes)) if invs[k] == iv and isometric(classes[k], Gr)), None)
            if j is None:
                classes.append(Gr)
                invs.append(iv)
                j = len(classes) - 1
            row[j] = row.get(j, 0) + 1
        T[i] = row
        i += 1
    h = len(classes)
    return classes, [[T[a].get(b, 0) for b in range(h)] for a in range(h)]


# ---------------------------------------------------------------- sublattice counts

def binary_aut(a, b, c):
    """|GL_2(Z)-automorphisms| of the even binary Gram [[a, b], [b, c]]."""
    return isometries([[a, b], [b, c]], [[a, b], [b, c]])


def sublattice_counts(G, Dmax):
    """N_D(L) for 1 <= D <= Dmax: rank-two sublattices whose even Gram matrix has determinant D.
    N_D = sum over reduced T = [[a, b], [b, c]] (0 <= 2b <= a <= c) of det D of r_L(T) / |Aut T|, where
    r_L(T) counts ordered pairs (x, y) with Gram matrix T. Reduced T has D >= 3ac/4."""
    m = minimum(G)
    Cmax = (4 * Dmax) // (3 * m)
    V = short_vectors(G, Cmax)
    n = len(G)
    pairs = {}
    amax = math.isqrt((4 * Dmax) // 3)
    for x, a in V:
        if a > amax:
            continue
        gx = [sum(G[i][j] * x[j] for j in range(n)) for i in range(n)]
        cmax = (4 * Dmax) // (3 * a)
        for y, c in V:
            if c < a or c > cmax:
                continue
            b = sum(y[i] * gx[i] for i in range(n))
            if b < 0 or 2 * b > a:
                continue
            D = a * c - b * b
            if 0 < D <= Dmax:
                pairs[(a, b, c)] = pairs.get((a, b, c), 0) + 1
    N = {}
    autc = {}
    for (a, b, c), k in pairs.items():
        if (a, b, c) not in autc:
            autc[(a, b, c)] = binary_aut(a, b, c)
        D = a * c - b * b
        N[D] = N.get(D, Fr(0)) + Fr(k, autc[(a, b, c)])
    assert all(v.denominator == 1 for v in N.values())
    return {D: int(v) for D, v in N.items()}


# ---------------------------------------------------------------- arithmetic helpers

def squarefree(n):
    k = 2
    while k * k <= n:
        if n % (k * k) == 0:
            return False
        k += 1
    return True


def fundamental(D):
    """True if -D is a fundamental discriminant (D > 0)."""
    if D % 4 == 3:
        return squarefree(D)
    if D % 4 == 0:
        return (D // 4) % 4 in (1, 2) and squarefree(D // 4)
    return False


def zeta_K_minus_one(d):
    """zeta_K(-1) for K = Q(sqrt d), d = 1 mod 4 prime (Siegel): (1/60) sum_{b^2 < d, b odd} sigma((d-b^2)/4)."""
    s = 0
    for b in range(-math.isqrt(d), math.isqrt(d) + 1):
        if b * b < d and (d - b * b) % 4 == 0:
            m = (d - b * b) // 4
            s += sum(k for k in range(1, m + 1) if m % k == 0)
    return Fr(s, 60)
