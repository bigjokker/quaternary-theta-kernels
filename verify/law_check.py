"""law_check.py: the product law of Section 7 in the genus (d, r), rebuilt from the Gram matrix of L_0.

For r = 11 or r = 19 (where S_2(Gamma_0(r)) is spanned by one newform f, 11a or 19a, and B_{r,inf} has two
types of maximal orders) and a prime d = 1 mod 4 in which r splits, the program:
  1. builds the genus by 2-neighbours from L_0 = (O, q_d) and checks the mass (r-1)^2 zeta_K(-1)/16;
  2. computes the neighbour matrices at the first primes p not dividing dr, the Hecke eigenvalues
     mu_p = a_p^2 - 2p (p inert in K) or a_p^2 (p split), with a_p counted from a Weierstrass equation of f,
     and the common eigenspace (the line of BC(f)); it must be one line;
  3. finds the classes with a vector z in L meet dL^# with q(z) = d; there must be two (the seed classes,
     Corollary cor:seedcount), and reads the unit index w_t of each type from its ternary Gross lattice;
  4. forms e_f on types (orthogonal to the constants for <x,y>_S = sum_t 8 x(t) y(t) / |Aut M_t|),
     oriented by sum_t n_t e_f(t) > 0, and checks Lemma lem:orient: 2 c_f(4) + 4 c_f(3) = 2 sum_t n_t e_f(t);
  5. checks B_v(D) = eps_r(D) (m_f(v)/8) c_f(D) c_f(dD) at every fundamental -D with D <= DMAX including multiples
     of d (eps_r(D) = 2 if r | D, else 1).
Every number is exact (integers and fractions). Exit status 0 means that every check passed.

Usage: python -I -B law_check.py d r [DMAX] [--json PATH]      (DMAX default 400)
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # python -I leaves the script folder out
from lattice import (det, genus_by_neighbours, neighbours, lll, isometric, aut_order, short_vectors,  # noqa: E402
                     sublattice_counts, nullspace, primitive, fundamental, zeta_K_minus_one, theta_counts,
                     lattice_basis, gram_of, invariant)

CURVES = {11: ('11a', [0, -1, 1, -10, -20]), 19: ('19a', [0, 1, 1, -9, -15])}   # a1 a2 a3 a4 a6
fails = []


def check(cond, what):
    print(('  ok    ' if cond else '  FAIL  ') + what, flush=True)
    if not cond:
        fails.append(what)


def is_prime(n):
    return n > 1 and all(n % k for k in range(2, int(n ** 0.5) + 1))


def a_p(coeffs, p):
    """a_p = p + 1 - #E(F_p), by counting points of y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6."""
    a1, a2, a3, a4, a6 = coeffs
    n = 1
    for x in range(p):
        rhs = x ** 3 + a2 * x * x + a4 * x + a6
        n += sum(1 for y in range(p) if (y * y + a1 * x * y + a3 * y - rhs) % p == 0)
    return p + 1 - n


def chi(d, p):
    """The character of K = Q(sqrt d) at p: 1 split, -1 inert, 0 ramified."""
    if p == 2:
        return 1 if d % 8 == 1 else -1
    if d % p == 0:
        return 0
    return 1 if pow(d, (p - 1) // 2, p) == 1 else -1


def seed_gram(d, r):
    """(O, q_d) with O = Z<1, (1+j)/2, i, (i+ij)/2>, i^2 = -1, j^2 = -r (r = 3 mod 4)."""
    return [[2 * d, d, 0, 0], [d, (r + d) // 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, (r + 1) // 2]]


def hecke_matrix(classes, invs, p):
    """T[i][j] = number of p-neighbours of L_i isometric to L_j (invariants first, then an exact test)."""
    h = len(classes)
    T = [[0] * h for _ in range(h)]
    for i, G in enumerate(classes):
        for Gn in neighbours(G, p):
            Gr = lll(Gn)[0]
            iv = invariant(Gr)
            js = [j for j in range(h) if invs[j] == iv and isometric(classes[j], Gr)]
            if len(js) != 1:
                raise SystemExit(f'neighbour of L_{i} at p = {p} matches {len(js)} classes')
            T[i][js[0]] += 1
    return T


def gross_gram(G, z, d):
    """Reduced even Gram matrix of the ternary lattice M/Zz with N(x) = 4q(x) - b(x,z)^2/d, through
    x -> 2d x - b(x,z) z, which maps M onto a lattice in z-perp with q(x') = d^2 N(x)."""
    n = len(G)
    gz = [sum(G[i][j] * z[j] for j in range(n)) for i in range(n)]
    imgs = [[2 * d * int(t == k) - gz[k] * z[t] for t in range(n)] for k in range(n)]
    P = lattice_basis(imgs)
    assert len(P) == n - 1
    A = gram_of(G, P)
    assert all(A[a][b] % (d * d) == 0 for a in range(n - 1) for b in range(n - 1))
    return lll([[A[a][b] // (d * d) for b in range(n - 1)] for a in range(n - 1)])[0]


def main():
    t0 = time.perf_counter()
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    jpath = sys.argv[sys.argv.index('--json') + 1] if '--json' in sys.argv else None
    if jpath in args:
        args.remove(jpath)
    d, r = int(args[0]), int(args[1])
    DMAX = int(args[2]) if len(args) > 2 else 400
    if r not in CURVES or not is_prime(d) or d % 4 != 1 or chi(d, r) != 1:
        raise SystemExit('need r in {11, 19} and a prime d = 1 mod 4 with r split in Q(sqrt d)')
    name, coeffs = CURVES[r]
    print(f'law_check d = {d}, r = {r} (f = {name}), DMAX = {DMAX}', flush=True)
    G0 = seed_gram(d, r)
    check(det(G0) == d * r * r, f'det L_0 = {det(G0)} = d r^2')

    # 1. genus
    classes, T2 = genus_by_neighbours(G0, 2)
    h = len(classes)
    aut = [aut_order(G) for G in classes]
    mass = sum(Fr(1, a) for a in aut)
    pred = Fr((r - 1) ** 2, 16) * zeta_K_minus_one(d)
    print(f'classes h = {h}; mass = {mass}; (r-1)^2 zeta_K(-1)/16 = {pred}', flush=True)
    check(mass == pred, 'mass formula: the 2-neighbour classes are the whole genus')
    invs = [invariant(G) for G in classes]

    # 2. the line of BC(f)
    ops, rows = {2: T2}, []
    primes = [p for p in range(2, 40) if is_prime(p) and (d * r) % p]
    space = None
    for p in primes:
        if p not in ops:
            ops[p] = hecke_matrix(classes, invs, p)
        Tp = ops[p]
        ap, cp = a_p(coeffs, p), chi(d, p)
        mu = ap * ap - (2 * p if cp == -1 else 0)
        nb = p * p + 1 if cp == -1 else (p + 1) ** 2
        check(all(sum(Tp[i]) == nb for i in range(h)), f'p = {p} ({"inert" if cp == -1 else "split"}): '
                                                         f'{nb} neighbours per class; a_p = {ap}, mu_p = {mu}')
        rows += [[Tp[i][j] - (mu if i == j else 0) for j in range(h)] for i in range(h)]
        space = nullspace(rows)
        print(f'  common eigenspace after p <= {p}: dimension {len(space)}', flush=True)
        if len(space) <= 1 and p >= 3:
            break
    check(len(space) == 1, 'the eigenvalues of BC(f) occur on exactly one line')
    v = primitive(space[0])
    for p, Tp in ops.items():
        ap, cp = a_p(coeffs, p), chi(d, p)
        mu = ap * ap - (2 * p if cp == -1 else 0)
        check(all(sum(Tp[i][j] * v[j] for j in range(h)) == mu * v[i] for i in range(h)), f'T_{p} v = {mu} v')
    check(sum(Fr(v[i], aut[i]) for i in range(h)) == 0, 'v is orthogonal to the constants')

    # 3. seed classes and their types
    seeds = []
    for i, G in enumerate(classes):
        zs = [z for z, zz in short_vectors(G, 2 * d)
              if zz == 2 * d and all(sum(G[a][b] * z[b] for b in range(4)) % d == 0 for a in range(4))]
        if zs:
            seeds.append((i, zs))
    check(len(seeds) == 2 and all(len(zs) == 2 for _, zs in seeds),
          f'two seed classes, each with z = +-z_0: {[(i, len(zs)) for i, zs in seeds]}')
    if fails:
        raise SystemExit(1)
    Nmax = d * DMAX
    gram3 = [gross_gram(classes[i], zs[0], d) for i, zs in seeds]
    th = [theta_counts(A, Nmax) for A in gram3]
    w = [1 + (2 * t[4] + 4 * t[3]) // 4 for t in th]
    aS = [aut[i] for i, _ in seeds]
    n_t = [Fr(8 * w[k], aS[k]) for k in range(2)]
    check(all(x in (1, 2) for x in n_t) and sorted(w) == ({11: [2, 3], 19: [1, 2]}[r]),
          f'types: w_t = {w}, |Aut M_t| = {aS} = 8 w_t / n_t with n_t = {[int(x) for x in n_t]}')
    for k in range(2):
        check(det(gram3[k]) == 32 * r * r, f'Gross lattice of seed L_{seeds[k][0]}: even Gram determinant '
                                           f'{det(gram3[k])} = 32 r^2; theta at 3, 4 = {th[k][3]}, {th[k][4]}')

    # 4. e_f, orientation, c_f, m_f(v)
    ip = lambda x, y: sum(Fr(8 * x[k] * y[k], aS[k]) for k in range(2))   # noqa: E731
    e = primitive([Fr(aS[0]), Fr(-aS[1])])                  # <e, 1>_S = 0, coprime integers
    if sum(n_t[k] * e[k] for k in range(2)) < 0:
        e = [-x for x in e]
    c = [sum(Fr(4 * e[k] * th[k][n], aS[k]) for k in range(2)) for n in range(Nmax + 1)]
    check(all(x.denominator == 1 for x in c) and c[0] == 0, 'c_f has integer coefficients and c_f(0) = 0')
    c = [int(x) for x in c]
    check(2 * c[4] + 4 * c[3] == 2 * sum(n_t[k] * e[k] for k in range(2)),
          f'orientation lemma: 2c(4) + 4c(3) = {2 * c[4] + 4 * c[3]} = 2 sum_t n_t e_f(t)')
    vS = [v[i] for i, _ in seeds]
    m = ip(vS, e) / ip(e, e)
    print(f'e_f on the seeds = {[str(x) for x in e]}; v on the seeds = {vS}; m_f(v) = {m}; '
          f'v|S on the e_f line: {ip(vS, [1, 1]) == 0}', flush=True)

    # 5. the law
    ND = [sublattice_counts(G, DMAX) for G in classes]
    B = lambda D: sum(Fr(v[i] * ND[i].get(D, 0), aut[i]) for i in range(h))   # noqa: E731
    used = nonzero = 0
    bad = []
    for D in range(1, DMAX + 1):
        if not fundamental(D) or D % d == 0:
            continue
        eps = 2 if D % r == 0 else 1
        lhs, rhs = B(D), eps * m / 8 * c[D] * c[d * D]
        used += 1
        nonzero += (lhs != 0)
        if lhs != rhs:
            bad.append((D, str(lhs), str(rhs)))
    check(not bad, f'product law at all {used} fundamental -D, D <= {DMAX}, {d} not dividing D '
                   f'({nonzero} with B_v(D) != 0)' + (f'; first failures {bad[:5]}' if bad else ''))
    dd = [D for D in range(1, DMAX + 1) if fundamental(D) and D % d == 0]
    rows_dd = [(D, B(D), (2 if D % r == 0 else 1) * m / 8 * c[D] * c[d * D]) for D in dd]
    agree_dd = sum(1 for _, a, b in rows_dd if a == b)
    check(agree_dd == len(dd), 'formula for fundamental discriminants divisible by d')
    print(f'additional check: fundamental -D with {d} | D ({len(dd)}): formula holds at {agree_dd}; '
          f'B_v != 0 at {sum(1 for _, a, _ in rows_dd if a)}', flush=True)
    result = {'d': d, 'r': r, 'f': name, 'DMAX': DMAX, 'classes': h, 'mass': str(mass), 'v': v,
              'seed_classes': [i for i, _ in seeds], 'w_t': w, 'aut_seeds': aS, 'e_f': [str(x) for x in e],
              'v_seeds': vS, 'm': str(m), 'D_checked': used, 'D_nonzero': nonzero, 'failures': bad,
              'd_divides_D': {'count': len(dd), 'formula_holds': agree_dd},
              'checks_failed': fails, 'seconds': round(time.perf_counter() - t0, 1)}
    print(f'run time {result["seconds"]} s', flush=True)
    if jpath:
        with open(jpath, 'w', encoding='utf-8') as fh:
            json.dump(result, fh, indent=1)
    if fails:
        print(f'FAILED: {len(fails)} check(s)')
        raise SystemExit(1)
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
