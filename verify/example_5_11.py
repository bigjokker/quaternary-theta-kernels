"""example_5_11.py: the worked example of the paper (d = 5, r = 11), rebuilt from the Gram matrix of L_0.

Uses the tabulated coefficients of 11a as input and checks the following.
  1. the genus found by 2-neighbours has the mass (r-1)^2 zeta_K(-1)/16, so it is complete;
  2. the kernel of T_2 (eigenvalue a_2^2 - 4 = 0 of the base change of 11a) is one line, spanned by v;
     T_3 acts on v by a_3^2 - 6 = -5;
  3. v is a relation among the theta series: sum_i v(i) theta_i / |Aut L_i| = 0 up to q^NTH;
  4. the seed classes are the classes with a vector z of norm d in L meet d L^#; there are two;
  5. the product law B_v(D) = eps(D) (m/8) c(D) c(dD) at every fundamental -D, D <= DMAX, including d dividing D,
     where eps(D) = 2 if r | D and 1 otherwise, and m is the seed coordinate of v.
Exit status 0 means that every check passed; any failure raises SystemExit(1).

Usage: python -I -B example_5_11.py [DMAX]     (default DMAX = 400; under a minute on one core)
"""
import os
import sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # python -I leaves the script folder out
from lattice import (det, genus_by_neighbours, neighbours, lll, isometric, aut_order, short_vectors,  # noqa: E402
                     sublattice_counts, nullspace, primitive, fundamental, zeta_K_minus_one, theta_counts,
                     lattice_basis, gram_of)

d, r = 5, 11
A2_11A = {2: -2, 3: -1, 7: -2, 13: 4}          # a_p of 11a (Cremona's table)
DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
NTH = 60
fails = []


def check(cond, what):
    print(('  ok    ' if cond else '  FAIL  ') + what)
    if not cond:
        fails.append(what)


def seed_gram(d, r):
    """(O, q_d) with O = Z<1, (1+j)/2, i, (i+ij)/2>, i^2 = -1, j^2 = -r (r = 3 mod 4)."""
    return [[2 * d, d, 0, 0], [d, (r + d) // 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, (r + 1) // 2]]


def hecke_matrix(classes, p):
    """T[i][j] = number of p-neighbours of L_i isometric to L_j."""
    h = len(classes)
    T = [[0] * h for _ in range(h)]
    for i, G in enumerate(classes):
        for Gn in neighbours(G, p):
            Gr = lll(Gn)[0]
            js = [j for j in range(h) if isometric(classes[j], Gr)]
            assert len(js) == 1
            T[i][js[0]] += 1
    return T


def gross_theta(G, z, d, Nmax):
    """theta_t(n), 0 <= n <= Nmax, of the ternary lattice M/Zz with N(x) = 4q(x) - b(x,z)^2/d.
    One representative per coset of Zz: t(x) = b(x,z)/d in {0, 1} (t(z) = 2)."""
    n = len(G)
    gz = [sum(G[i][j] * z[j] for j in range(n)) for i in range(n)]
    th = [0] * (Nmax + 1)
    th[0] = 1                                   # x = 0
    C = (Nmax + d) // 2                         # x^T G x = (N + d t^2)/2
    for x, xx in short_vectors(G, C):
        bz = sum(x[i] * gz[i] for i in range(n))
        assert bz % d == 0
        t = bz // d
        if t not in (0, 1):
            continue
        N = 2 * xx - d * t * t
        if N <= Nmax:
            th[N] += 1
    return th


def gross_gram(G, z, d):
    """Reduced even Gram matrix of the ternary lattice M/Zz with N(x) = 4q(x) - b(x,z)^2/d.
    Uses x -> x' = 2d x - b(x,z) z, which maps M onto a lattice P in z-perp with q(x') = d^2 N(x)."""
    n = len(G)
    gz = [sum(G[i][j] * z[j] for j in range(n)) for i in range(n)]
    imgs = []
    for k in range(n):
        bz = gz[k]                                   # b(e_k, z)
        imgs.append([2 * d * int(t == k) - bz * z[t] for t in range(n)])
    P = lattice_basis(imgs)
    assert len(P) == n - 1
    A = gram_of(G, P)                                # b(x', y') = d^2 (even Gram of N)
    assert all(A[a][b] % (d * d) == 0 for a in range(n - 1) for b in range(n - 1))
    return lll([[A[a][b] // (d * d) for b in range(n - 1)] for a in range(n - 1)])[0]


def form_text(A):
    """The ternary form N(x) = x^T A x / 2 as a polynomial in x, y, z."""
    v = 'xyz'
    terms = [f'{A[i][i] // 2}{v[i]}^2' for i in range(3)]
    terms += [f'{A[i][j]:+d}{v[i]}{v[j]}' for i in range(3) for j in range(i + 1, 3) if A[i][j]]
    return ' '.join([terms[0]] + [t if t[0] in '+-' else '+' + t for t in terms[1:]])


def main():
    print(f'example d = {d}, r = {r}, DMAX = {DMAX}')
    G0 = seed_gram(d, r)
    check(det(G0) == d * r * r, f'det L_0 = {det(G0)} = d r^2')
    classes, T2 = genus_by_neighbours(G0, 2)
    h = len(classes)
    aut = [aut_order(G) for G in classes]
    mass = sum(Fr(1, a) for a in aut)
    pred = Fr((r - 1) ** 2, 16) * zeta_K_minus_one(d)
    print(f'classes h = {h}; |Aut| = {aut}; mass = {mass}; (r-1)^2 zeta_K(-1)/16 = {pred}')
    check(mass == pred, 'mass formula: the 2-neighbour classes are the whole genus')
    for i, G in enumerate(classes):
        print(f'  L_{i}: Gram {G}')
    print(f'T_2 = {T2}')
    mu2 = A2_11A[2] ** 2 - 2 * 2                # 2 is inert in Q(sqrt 5)
    K = nullspace([[T2[i][j] - (mu2 if i == j else 0) for j in range(h)] for i in range(h)])
    check(len(K) == 1, f'kernel of T_2 - ({mu2}) is one line')
    v = primitive(K[0])
    print(f'v = {v}')
    T3 = hecke_matrix(classes, 3)
    mu3 = A2_11A[3] ** 2 - 2 * 3                # 3 is inert in Q(sqrt 5)
    check(all(sum(T3[i][j] * v[j] for j in range(h)) == mu3 * v[i] for i in range(h)),
          f'T_3 v = ({mu3}) v')
    th = [theta_counts(G, NTH) for G in classes]
    check(all(sum(Fr(v[i] * th[i][k], aut[i]) for i in range(h)) == 0 for k in range(NTH + 1)),
          f'sum_i v(i) theta_i(n)/|Aut L_i| = 0 for n <= {NTH} (v is a theta relation)')
    check(sum(Fr(v[i], aut[i]) for i in range(h)) == 0, 'v is orthogonal to the constants')

    # seed classes
    seeds = []
    for i, G in enumerate(classes):
        zs = []
        for z, zz in short_vectors(G, 2 * d):
            if zz == 2 * d and all(sum(G[a][b] * z[b] for b in range(4)) % d == 0 for a in range(4)):
                zs.append(z)
        if zs:
            seeds.append((i, zs))
    print('seed classes (index, number of z): ' + ', '.join(f'L_{i} ({len(zs)})' for i, zs in seeds))
    check(len(seeds) == 2 and all(len(zs) == 2 for _, zs in seeds), 'two seed classes, each with z = +-z_0')
    S = [i for i, _ in seeds]
    a_S = [aut[i] for i in S]
    print(f'seed |Aut| = {a_S}')
    Nmax = d * DMAX
    gth = [gross_theta(classes[i], zs[0], d, Nmax) for i, zs in seeds]
    for k, (i, zs) in enumerate(seeds):
        A = gross_gram(classes[i], zs[0], d)
        tA = theta_counts(A, 60)
        check(tA == gth[k][:61], f'Gross form of L_{i} (z = {zs[0]}): N = {form_text(A)}, det {det(A)}; '
                                 f'theta at 3, 4, 15, 20 = {[tA[n] for n in (3, 4, 15, 20)]}')
    # e_f: the combination with c_f = 4 sum_t e(t) theta_t / a_t a cusp form; S_2(11) has dimension one
    e = primitive([Fr(a_S[0]), Fr(-a_S[1])])
    cf = [4 * (Fr(e[0] * gth[0][n], a_S[0]) + Fr(e[1] * gth[1][n], a_S[1])) for n in range(Nmax + 1)]
    if 2 * cf[4] + 4 * cf[3] < 0:
        e = [-x for x in e]
        cf = [-x for x in cf]
    check(cf[0] == 0 and all(x.denominator == 1 for x in cf), 'c_f is integral with constant term 0')
    c = [int(x) for x in cf]
    print(f'e_f on the seeds = {e}; c(n), n < 40: ' + ' '.join(f'{n}:{c[n]}' for n in range(40) if c[n]))
    vS = [v[i] for i in S]
    ipS = lambda x, y: sum(Fr(8 * x[k] * y[k], a_S[k]) for k in range(2))  # noqa: E731
    m = ipS(vS, e) / ipS(e, e)
    print(f'v on the seeds = {vS}; m = <v|S, e>_S / <e, e>_S = {m}')

    # sublattice counts and the product law
    ND = [sublattice_counts(G, DMAX) for G in classes]
    B = lambda D: sum(Fr(v[i] * ND[i].get(D, 0), aut[i]) for i in range(h))  # noqa: E731
    B1 = lambda D: sum(Fr(ND[i].get(D, 0), aut[i]) for i in range(h))      # noqa: E731
    used = nonzero = 0
    for D in range(1, DMAX + 1):
        if not fundamental(D) or D % d == 0:
            continue
        eps = 2 if D % r == 0 else 1
        lhs, rhs = B(D), eps * m / 8 * c[D] * c[d * D]
        used += 1
        nonzero += (rhs != 0)
        if lhs != rhs:
            check(False, f'law at D = {D}: B_v = {lhs}, eps (m/8) c(D) c(dD) = {rhs}')
    check(not fails, f'product law at all {used} fundamental -D, D <= {DMAX}, {d} not dividing D '
                     f'({nonzero} with both sides nonzero)')
    print('table (D: N_D(L_i) for each class; B_1; B_v; c(D); c(dD)):')
    for D in [3, 4, 7, 11, 12, 15, 16, 19, 20, 23, 24, 27, 28, 31, 35, 39, 40, 43, 44, 47]:
        if D <= DMAX:
            print(f'  {D:3d}: {[ND[i].get(D, 0) for i in range(h)]}  B_1 = {B1(D)}  B_v = {B(D)}  '
                  f'c(D) = {c[D]}  c(dD) = {c[d * D]}  fundamental = {fundamental(D)}')
    # Also require equality at fundamental discriminants divisible by d.
    dd = [D for D in range(1, DMAX + 1) if fundamental(D) and D % d == 0]
    rows = [(D, B(D), (2 if D % r == 0 else 1) * m / 8 * c[D] * c[d * D]) for D in dd]
    check(all(a==b for _,a,b in rows), 'product law including fundamental discriminants divisible by d')
    if DMAX==400:
        check((used,nonzero,len(dd),[D for D,a,_ in rows if a])==(102,46,20,[15,115,335]),
              'range and nonzero counts in Computation 10.2')
    print(f'fundamental -D with {d} | D ({len(dd)}): the formula holds at '
          f'{sum(1 for _, a, b in rows if a == b)}; nonzero B at {sum(1 for _, a, _ in rows if a)}')
    print('  ' + '; '.join(f'{D}: B = {a}, formula = {b}' for D, a, b in rows if a or b))
    if DMAX>=12:
        check(B(3)==-Fr(1,8) and B(4)==Fr(1,8) and B(11)==Fr(1,4) and B(12)==-Fr(1,8)
              and B(12)+2*B(3)==-Fr(c[12]*c[60],8), 'worked examples at D = 3, 4, 11, 12')
    other = [D for D in range(1, DMAX + 1) if B(D) != 0 and not fundamental(D)]
    agree = [D for D in other if B(D) == (2 if D % r == 0 else 1) * m / 8 * c[D] * c[d * D]]
    print(f'outside the range: {len(other)} D with B_v(D) != 0 (nonfundamental); '
          f'the same formula holds at {len(agree)} of them: {agree[:12]}')
    if fails:
        print(f'FAILED: {len(fails)} check(s)')
        raise SystemExit(1)
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
