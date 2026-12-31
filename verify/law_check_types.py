"""law_check_types.py: Theorem 7.5 at a level with several types of maximal orders.

Same checks as package/law_check.py, but e_f on the types and the numbers n_t come from a Brandt file written
by brandt_types.py (Sage), and the line of BC(f) is found modulo a large prime and then verified exactly.
Steps:
  1. genus of L_0 = (O, q_d) by 2-neighbours, mass check. r is an odd prime. For r = 3 mod 4, O is the order of
     Section 11.1 (law_check.seed_gram); for r = 1 mod 4 it is the maximal order of the Brandt file;
  2. neighbour matrices at 2, 3, 5, 7 (p not dividing dr) until the common eigenspace for the eigenvalues
     mu_p of BC(f) is one line modulo P = 2^61 - 1; rational reconstruction; exact eigen check at every p used;
  3. seed classes (Corollary cor:seedcount): their number must be the type number T of the Brandt file; each seed
     is matched to a type by an isometry of its Gross lattice with the type's ternary Gram matrix;
  4. w_t from theta_t(3), theta_t(4); n_t from the Brandt file; check |Aut M_t| = 8 w_t / n_t and
     <e_f, 1>_S = 0; orientation sum_t n_t e_f(t) > 0 when this sum is not 0, and Lemma lem:orient;
     c_f is an eigenform of the weight 3/2
     Hecke operators T(p^2), p = 3, 5, 7 (p not r), with the eigenvalues a_p(f) (this checks the Sage input e_f);
  5. Theorem 7.5 in the form tau_f B_v(D) = eps_r(D) <v|_S, e_f>_S c_f(D) c_f(dD) / 8, with
     tau_f = <e_f^3, 1>_S, at every fundamental -D <= DMAX with d not dividing D; the factorisation with one
     constant. The equation with tau_f is checked also for d | D. The m_f(v)/8 comparison is diagnostic.
Usage: python -I -B law_check_types.py d data/BRANDT_67a.json [DMAX] [--json OUT]
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lattice import (det, genus_by_neighbours, aut_order, short_vectors, sublattice_counts, fundamental,  # noqa: E402
                     zeta_K_minus_one, theta_counts, invariant, isometric, primitive, lll)
from law_check import a_p, chi, seed_gram, hecke_matrix, gross_gram, is_prime  # noqa: E402

P = (1 << 61) - 1
fails = []


def check(cond, what):
    print(('  ok    ' if cond else '  FAIL  ') + what, flush=True)
    if not cond:
        fails.append(what)


def kernel_mod(rows, n):
    """Basis of {x in F_P^n : rows x = 0}."""
    A = [[x % P for x in row] for row in rows]
    piv, r = [], 0
    for c in range(n):
        k = next((i for i in range(r, len(A)) if A[i][c]), None)
        if k is None:
            continue
        A[r], A[k] = A[k], A[r]
        inv = pow(A[r][c], P - 2, P)
        A[r] = [x * inv % P for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(a - f * b) % P for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(n) if c not in piv]
    out = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-A[i][fc]) % P
        out.append(v)
    return out


def ratrec(a):
    """Rational reconstruction of a mod P with numerator and denominator below sqrt(P/2)."""
    bound = int((P // 2) ** 0.5)
    r0, r1, s0, s1 = P, a % P, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        raise ValueError('reconstruction failed')
    return Fr(r1, s1)


def order_gram(order, d):
    """Even Gram matrix of q_d = nrd + ((d-1)/4) trd^2 on the maximal order of the Brandt file."""
    N, t = order['trace_form'], order['trd']
    c = (d - 1) // 2
    return [[N[k][m] + c * t[k] * t[m] for m in range(4)] for k in range(4)]


def main():
    t0 = time.perf_counter()
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    jpath = sys.argv[sys.argv.index('--json') + 1] if '--json' in sys.argv else None
    if jpath in args:
        args.remove(jpath)
    d, bpath = int(args[0]), args[1]
    DMAX = int(args[2]) if len(args) > 2 else 300
    Bd = json.load(open(bpath, encoding='utf-8'))
    r, coeffs, ap_file = Bd['r'], Bd['a_invariants'], {int(k): v for k, v in Bd['ap'].items()}
    types = Bd['types']
    T = len(types)
    print(f'law_check_brandt d = {d}, r = {r} (f = {Bd["label"]}, rank {Bd["analytic_rank"]}), T = {T}, '
          f'DMAX = {DMAX}', flush=True)
    assert r % 2 == 1 and is_prime(r) and d % 4 == 1 and is_prime(d) and chi(d, r) == 1
    check(all(a_p(coeffs, p) == ap_file[p] for p in ap_file if p < 30 and r % p),
          'a_p of the Brandt file agree with point counts on the Weierstrass equation (p < 30)')

    G0 = seed_gram(d, r) if r % 4 == 3 else order_gram(Bd['order'], d)
    check(det(G0) == d * r * r and all(G0[k][k] % 2 == 0 for k in range(4)),
          f'L_0 = (O, q_d) is even, with determinant d r^2 = {d * r * r}')
    classes, T2 = genus_by_neighbours(G0, 2)
    h = len(classes)
    aut = [aut_order(G) for G in classes]
    mass = sum(Fr(1, a) for a in aut)
    pred = Fr((r - 1) ** 2, 16) * zeta_K_minus_one(d)
    print(f'classes h = {h}; mass = {mass}; (r-1)^2 zeta_K(-1)/16 = {pred}; '
          f'{time.perf_counter() - t0:.0f} s', flush=True)
    check(mass == pred, 'mass formula: the 2-neighbour classes are the whole genus')
    invs = [invariant(G) for G in classes]

    ops = {2: T2}
    K = None
    used = []
    for p in [p for p in (2, 3, 5, 7, 11, 13) if (d * r) % p]:
        if p not in ops:
            ops[p] = hecke_matrix(classes, invs, p)
        cp = chi(d, p)
        mu = ap_file[p] ** 2 - (2 * p if cp == -1 else 0)
        Mp = [[ops[p][i][j] - (mu if i == j else 0) for j in range(h)] for i in range(h)]
        used.append((p, mu))
        if K is None:
            K = kernel_mod(Mp, h)
        else:
            # restrict to the current kernel: find combinations y with Mp (K^T y) = 0
            img = [[sum(Mp[i][j] * K[k][j] for j in range(h)) % P for k in range(len(K))] for i in range(h)]
            Y = kernel_mod(img, len(K))
            K = [[sum(y[k] * K[k][j] for k in range(len(K))) % P for j in range(h)] for y in Y]
        print(f'  after p = {p} (mu = {mu}): eigenspace dimension mod P = {len(K)}; '
              f'{time.perf_counter() - t0:.0f} s', flush=True)
        if len(K) <= 1 and len(used) >= 2:
            break
    check(len(K) == 1, 'the eigenvalues of BC(f) occur on at most one line (modulo P)')
    k0 = next(j for j in range(h) if K[0][j])
    inv0 = pow(K[0][k0], P - 2, P)
    v = primitive([ratrec(x * inv0 % P) for x in K[0]])
    for p, mu in used:
        check(all(sum(ops[p][i][j] * v[j] for j in range(h)) == mu * v[i] for i in range(h)),
              f'exact: T_{p} v = {mu} v')
    check(sum(Fr(v[i], aut[i]) for i in range(h)) == 0, 'v is orthogonal to the constants')

    seeds = []
    for i, G in enumerate(classes):
        zs = [z for z, zz in short_vectors(G, 2 * d)
              if zz == 2 * d and all(sum(G[a][b] * z[b] for b in range(4)) % d == 0 for a in range(4))]
        if zs:
            seeds.append((i, zs))
    check(len(seeds) == T and all(len(zs) == 2 for _, zs in seeds),
          f'{len(seeds)} seed classes (type number {T}), each with z = +-z_0')
    if fails:
        raise SystemExit(1)
    Nmax = d * DMAX
    tinfo = []
    tgrams = [lll(t['gram3'])[0] for t in types]   # the Brandt file's Gram matrices are not reduced
    for i, zs in seeds:
        A = gross_gram(classes[i], zs[0], d)
        match = [t for t in range(T) if det(A) == det(tgrams[t]) and isometric(lll(A)[0], tgrams[t])]
        tinfo.append((i, A, match))
    check(all(len(m) == 1 for _, _, m in tinfo) and len({m[0] for _, _, m in tinfo}) == T,
          f'each seed matches exactly one type by its Gross lattice: {[(i, m) for i, _, m in tinfo]}')
    if fails:
        raise SystemExit(1)
    th, w, n_t, aS, e = [], [], [], [], []
    for i, A, m in tinfo:
        t = types[m[0]]
        tt = theta_counts(A, Nmax)
        th.append(tt)
        w.append(1 + (2 * tt[4] + 4 * tt[3]) // 4)
        n_t.append(t['n_t'])
        aS.append(aut[i])
        assert len(t['e_f']) == 1
        e.append(t['e_f'][0])
    check(all(aS[k] * n_t[k] == 8 * w[k] for k in range(T)),
          f'|Aut M_t| = 8 w_t / n_t: |Aut| = {aS}, w = {w}, n = {n_t}')
    ipS = lambda x, y: sum(Fr(8 * x[k] * y[k], aS[k]) for k in range(T))   # noqa: E731
    check(ipS(e, [1] * T) == 0, f'<e_f, 1>_S = 0 for e_f = {e}')
    if sum(n_t[k] * e[k] for k in range(T)) < 0:
        e = [-x for x in e]
    c = [sum(Fr(4 * e[k] * th[k][n], aS[k]) for k in range(T)) for n in range(Nmax + 1)]
    integral = all(x.denominator == 1 for x in c)
    check(integral, 'all computed c_f coefficients are integral')
    print(f'c_f integral: {integral}; c(n), n < 60: ' + ' '.join(f'{n}:{c[n]}' for n in range(60) if c[n]),
          flush=True)
    check(2 * c[4] + 4 * c[3] == 2 * sum(n_t[k] * e[k] for k in range(T)),
          f'orientation lemma: 2c(4) + 4c(3) = {2 * c[4] + 4 * c[3]} = 2 sum_t n_t e_f(t)')
    hk = []
    for p in (3, 5, 7):
        if r % p == 0:
            continue
        top = Nmax // (p * p)
        ok = all(c[p * p * n] + chi(-n, p) * c[n] + (p * c[n // (p * p)] if n % (p * p) == 0 else 0)
                 == ap_file[p] * c[n] for n in range(1, top + 1))      # chi(-n, p) is the Legendre symbol (-n/p)
        hk.append((p, top, ok))
    check(all(ok for _, _, ok in hk), 'c_f is an eigenform of T(p^2) in weight 3/2 with eigenvalue a_p(f): '
          + ', '.join(f'p = {p} for n <= {top}' for p, top, _ in hk))
    vS = [v[i] for i, _, _ in tinfo]
    m = ipS(vS, e) / ipS(e, e)
    e3 = sum(Fr(8 * e[k] ** 3, aS[k]) for k in range(T))
    online = all(vS[j] * e[k] == vS[k] * e[j] for j in range(T) for k in range(T))
    print(f'seeds {[i for i, _, _ in tinfo]}: e_f = {e}, v = {vS}, <e,e>_S = {ipS(e, e)}, '
          f'<v|S,e>_S = {ipS(vS, e)}, <e^3,1>_S = {e3}, m_f(v) = {m}; v|S on the e_f line: {online}', flush=True)

    ND = [sublattice_counts(G, DMAX) for G in classes]
    B = lambda D: sum(Fr(v[i] * ND[i].get(D, 0), aut[i]) for i in range(h))   # noqa: E731
    ve = ipS(vS, e)
    law = lambda D: e3 * B(D) == (2 if D % r == 0 else 1) * ve / 8 * c[D] * c[d * D]   # noqa: E731
    used_D = nonzero = 0
    bad, bad_m = [], 0
    for D in range(1, DMAX + 1):
        if not fundamental(D) or D % d == 0:
            continue
        eps = 2 if D % r == 0 else 1
        used_D += 1
        nonzero += (B(D) != 0)
        if not law(D):
            bad.append((D, str(B(D)), str(c[D] * c[d * D])))
        bad_m += (B(D) != eps * m / 8 * c[D] * c[d * D])
    check(not bad, f'Theorem 7.5, tau_f B_v(D) = eps <v|S,e_f>_S c(D) c(dD) / 8 with tau_f = <e^3,1>_S = {e3}, '
                   f'at all {used_D} fundamental -D, D <= {DMAX}, {d} not dividing D ({nonzero} with B_v(D) != 0)'
                   + (f'; first failures {bad[:6]}' if bad else ''))
    print(f'for comparison: B_v(D) = eps (m_f(v)/8) c(D) c(dD) fails at {bad_m} of these D', flush=True)
    ratios, zero_mismatch = {}, []
    for D in range(1, DMAX + 1):
        if not fundamental(D) or D % d == 0:
            continue
        eps = 2 if D % r == 0 else 1
        cc = eps * c[D] * c[d * D]
        if cc:
            q = B(D) / cc
            ratios[str(q)] = ratios.get(str(q), 0) + 1
        elif B(D):
            zero_mismatch.append(D)
    print(f'kappa = B_v(D) / (eps c(D) c(dD)) over the {sum(ratios.values())} D with c(D) c(dD) != 0: {ratios}; '
          f'B != 0 where c(D) c(dD) = 0 at {zero_mismatch}; m/8 = {m / 8}', flush=True)
    check(len(ratios) <= 1 and not zero_mismatch, 'factorisation with one constant kappa_d for the genus')
    dd = [D for D in range(1, DMAX + 1) if fundamental(D) and D % d == 0]
    agree = sum(1 for D in dd if law(D))
    check(agree == len(dd), 'Theorem 7.5 for fundamental discriminants divisible by d')
    print(f'additional check: fundamental -D with {d} | D ({len(dd)}, {sum(1 for D in dd if B(D))} with B != 0): '
          f'the formula holds at {agree}', flush=True)
    res = {'d': d, 'r': r, 'f': Bd['label'], 'DMAX': DMAX, 'classes': h, 'mass': str(mass), 'T': T,
           'seeds': [i for i, _, _ in tinfo], 'types_matched': [m[0] for _, _, m in tinfo], 'w_t': w, 'n_t': n_t,
           'aut_seeds': aS, 'e_f': e, 'v_seeds': vS, 'm': str(m), 'ee_S': str(ipS(e, e)),
           've_S': str(ipS(vS, e)), 'e3_S': str(e3), 'v_on_e_line': online, 'c_integral': integral, 'D_checked': used_D,
           'D_nonzero': nonzero, 'failures': bad, 'm_form_failures': bad_m, 'hecke_checks': hk,
           'd_divides_D': [len(dd), sum(1 for D in dd if B(D)), agree], 'kappa_ratios': ratios,
           'B_nonzero_where_cc_zero': zero_mismatch, 'checks_failed': fails,
           'seconds': round(time.perf_counter() - t0, 1)}
    print(f'run time {res["seconds"]} s', flush=True)
    if jpath:
        with open(jpath, 'w', encoding='utf-8') as fh:
            json.dump(res, fh, indent=1)
    if fails:
        print(f'FAILED: {len(fails)} check(s)')
        raise SystemExit(1)
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
