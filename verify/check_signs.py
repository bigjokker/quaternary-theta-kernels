"""Independent exact signs via Manin symbols over Q. Prime N only.
Reference: J. E. Cremona, Algorithms for Modular Elliptic Curves, 2nd ed.
(1997), chapter 2, pp. 17, 19, 23 and 28. Columns represent {g0, g infinity}.
The exact linear algebra uses SymPy over the rational numbers.
"""

import sympy as S
from fractions import Fraction as F


def signs(N):
    eye = S.eye(N + 1)

    def idx(c, d):
        if d % N == 0:
            assert c % N != 0
            return N
        return c * pow(d, -1, N) % N

    def el(c, d):
        return eye[:, idx(c, d)]

    pairs = [(c, 1) for c in range(N)] + [(1, 0)]
    rel = []
    for c, d in pairs:
        rel.extend(
            [
                el(c, d) + el(-d, c),
                el(c, d) + el(c + d, -c) + el(d, -c - d),
                el(c, d) - el(-c, d),
            ]
        )
    mat, piv = S.Matrix.hstack(*rel).T.rref()
    free = [i for i in range(N + 1) if i not in piv]
    project = eye[free, :]
    for i, j in enumerate(piv):
        project[:, j] = -mat[i, free].T
    assert project * S.Matrix.hstack(*rel) == S.zeros(len(free), len(rel))

    def from_infty(h, k):
        # chain from infinity through successive convergents
        if k == 0:
            return S.zeros(N + 1, 1)
        if k < 0:
            h, k = -h, -k
        prev = (0, 1)
        current = (1, 0)
        y = S.zeros(N + 1, 1)
        while k:
            m, t = divmod(h, k)
            nex = (prev[0] + m * current[0], prev[1] + m * current[1])
            det = nex[0] * current[1] - nex[1] * current[0]
            assert abs(det) == 1
            y += el(det * nex[1], current[1])
            prev, current = current, nex
            h, k = k, t
        return y

    # g=[[1,0],[c,1]] or S, with W(z)=-1/(Nz)
    W = S.Matrix.hstack(*[from_infty(-c, N) for c in range(N)], -from_infty(0, N))
    Wp = project * W[:, free]
    assert Wp * project == project * W and Wp**2 == S.eye(len(free))
    delta = S.Matrix([[int(c % N == 0) - int(d % N == 0) for c, d in pairs]])
    b = delta[:, free]
    assert b * project == delta and b * Wp == -b and b.rank() == 1
    # H^+ has dimension g+1, boundary dimension 1 and W eigenvalue -1.
    neg = (len(free) + Wp.trace()) // 2
    pos = len(free) - neg - 1
    print("level", N, "dim S2", pos + neg, "root +1", pos, "root -1", neg)

    def rep(i):
        return ((0, 1), (1, i)) if i < N else ((1, 0), (0, 1))

    def hecke(p):
        def t(h, k):
            z = from_infty(p * h, k)
            for i in range(p):
                z += from_infty(h + i * k, p * k)
            return z

        T = project * S.Matrix.hstack(*[t(*rep(i)[1]) - t(*rep(i)[0]) for i in free])
        assert T * Wp == Wp * T and b * T == (p + 1) * b
        return T

    expected = {
        43: ((1, 2), (1, 0, -2)),
        61: ((1, 1), (1, -1, -3, 1)),
        67: ((1, 3, 1), (1, -1, -3, 2)),
        79: ((1, 1), (1, 0, -6, 0, 8, -1)),
    }
    if N in expected:
        T = hecke(2)
        for w in (1, -1):
            basis = S.Matrix.hstack(*((Wp - w * S.eye(len(free))).col_join(b)).nullspace())
            T0 = basis.solve_least_squares(T * basis)
            assert basis * T0 == T * basis
            assert tuple(T0.charpoly().all_coeffs()) == expected[N][int(w == -1)]
            if N == 43 and w == 1:
                # Identify the level-43 line used by the plane-count check.
                T3 = hecke(3)
                a3 = basis.solve_least_squares(T3 * basis)[0, 0]
                assert T3 * basis == a3 * basis and a3 == -2
                print("  Rational form at level 43, a_3 =", a3)
            if N in (43, 79):
                assert T0.charpoly().is_irreducible
            print(
                "  W =",
                w,
                "T2 characteristic polynomial",
                S.factor(T0.charpoly().as_expr()),
            )
    return int(pos), int(neg)


def splitdim(d, r):
    """Dimension of the character space, removing oldforms and pairing conjugates."""

    def hit(n, k):
        return sum(
            (1 if pow(x, (d - 1) // 2, d) == 1 else -1)
            for x in range(n)
            if (x * x + k * x + 1) % n == 0
        )

    def cusp(n):
        return (
            F((d + 1) * (r + 1 if n > d else 1), 12)
            - (2 if n > d else 1)
            - F(hit(n, 0), 4)
            - F(hit(n, 1), 3)
        )

    return (cusp(d * r) - 2 * cusp(d)) / 2


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions, omit -O")
    # On cusp forms the root number is minus the Fricke eigenvalue.
    for n, expected in {
        11: (1, 0),
        17: (1, 0),
        19: (1, 0),
        29: (2, 0),
        37: (1, 1),
        43: (2, 1),
        61: (3, 1),
        67: (3, 2),
        79: (5, 1),
    }.items():
        assert signs(n) == expected
    for group, expected in [
        (
            [
                (5, 11),
                (5, 19),
                (17, 19),
                (37, 11),
                (13, 3),
                (37, 3),
                (29, 7),
                (53, 7),
                (53, 11),
                (13, 43),
                (5, 79),
            ],
            [2, 4, 14, 16, 1, 3, 7, 13, 22, 24, 19],
        ),
        (
            [(17, 67), (5, 29), (13, 17), (5, 61), (5, 11), (13, 3), (17, 19)],
            [50, 7, 10, 15, 2, 1, 14],
        ),
    ]:
        values = [splitdim(*pair) for pair in group]
        assert values == expected, values
        print("Character lines per genus", [int(v) for v in values], "sum", sum(values))
    print("Sign and dimension checks passed for 6.60.")


if __name__ == "__main__":
    main()
