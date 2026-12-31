"""brandt_types.py: Brandt data on types for one prime level r and one rational newform f.

SageMath. For B ramified at r and infinity (Sage's BrandtModule(r)):
  - the right ideal classes I_i of the fixed maximal order, their left orders, grouped into types by the
    isometry class of Gross's ternary lattice S(O) = {y in Z + 2O : trd y = 0} with nrd;
  - the Brandt operators at p = 2, 3, 5, 7, the convention test (which of T, T^t fixes the constant function),
    and the eigenvector e of f as a function on ideal classes (eigenvalues a_p(f));
  - per type: n_t (number of ideal classes), the even Gram matrix of nrd on S_t, and e_f(t) (checked constant on
    the classes of one type);
  - one maximal order O of B (Sage's order of the Brandt module): a Z-basis, the matrix trd(x_k conj(x_l)) and the
    vector trd(x_k). From these, law_check_types.py forms L_0 = (O, q_d) when r = 1 mod 4.
Output: JSON with the curve's a-invariants and a_p for p < 60.
Usage: sage -python brandt_types.py r LABEL OUT.json      (LABEL e.g. 67a1)
"""
import json
import sys

from sage.all import BrandtModule, EllipticCurve, QQ, ZZ, matrix, vector, QuadraticForm, prime_range


def ternary_gram(O):
    """Even Gram matrix (x^T G x = 2 nrd x) of S(O) = (Z + 2O) meet trace zero."""
    A = O.quaternion_algebra()
    gens = [A(1)] + [2 * b for b in O.basis()]
    rows = [list(g.coefficient_tuple()) for g in gens]
    den = lcm_list([QQ(c).denominator() for r in rows for c in r])
    M = matrix(ZZ, [[ZZ(c * den) for c in r] for r in rows])
    H = M.hermite_form(include_zero_rows=False)
    basis = [A([QQ(c) / den for c in r]) for r in H.rows()]
    assert len(basis) == 4
    tr = matrix(ZZ, [[ZZ(b.reduced_trace()) for b in basis]])
    K = tr.right_kernel_matrix()
    S = [sum(K[k][m] * basis[m] for m in range(4)) for k in range(K.nrows())]
    assert len(S) == 3 and all(y.reduced_trace() == 0 for y in S)
    G = matrix(ZZ, 3, 3, lambda a, b: ZZ((S[a] * S[b].conjugate()).reduced_trace()))
    return G


def lcm_list(xs):
    from sage.all import lcm
    out = 1
    for x in xs:
        out = lcm(out, x)
    return out


def main():
    r, label, outp = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    E = EllipticCurve(label)
    assert E.conductor() == r
    ap = {int(p): int(E.ap(p)) for p in prime_range(60)}
    Bm = BrandtModule(r)
    ideals = Bm.right_ideals()
    h = len(ideals)
    grams = [ternary_gram(I.left_order()) for I in ideals]
    qfs = [QuadraticForm(ZZ, G) for G in grams]
    type_of, reps = [], []
    for i in range(h):
        t = next((k for k, j in enumerate(reps) if qfs[i].is_globally_equivalent_to(qfs[j])), None)
        if t is None:
            reps.append(i)
            t = len(reps) - 1
        type_of.append(t)
    T = len(reps)
    ones = vector(QQ, [1] * h)
    ops, conv = {}, {}
    for p in (2, 3, 5, 7):
        if r % p == 0:
            continue
        M = Bm.hecke_matrix(p).change_ring(QQ)
        if M * ones == (p + 1) * ones:
            conv[p] = 'T acts on functions as columns'
            F = M
        elif M.transpose() * ones == (p + 1) * ones:
            conv[p] = 'T^t acts on functions as columns'
            F = M.transpose()
        else:
            raise SystemExit(f'neither T_{p} nor its transpose fixes the constant function')
        ops[p] = F
    rows = []
    for p, F in ops.items():
        rows += list(F - ap[p])
    K = matrix(QQ, rows).right_kernel_matrix()
    assert K.nrows() == 1, f'eigenspace of f on ideal classes has dimension {K.nrows()}'
    e = list(K[0])
    den = lcm_list([QQ(x).denominator() for x in e])
    e = [ZZ(x * den) for x in e]
    from sage.all import gcd
    g = 0
    for x in e:
        g = gcd(g, x)
    e = [x // g for x in e]
    types = []
    for t in range(T):
        members = [i for i in range(h) if type_of[i] == t]
        vals = sorted(set(e[i] for i in members))
        types.append({'type': t, 'classes': members, 'n_t': len(members), 'e_f': [int(x) for x in vals],
                      'gram3': [[int(x) for x in row] for row in grams[reps[t]]],
                      'det3': int(grams[reps[t]].det())})
    O = Bm.order_of_level_N()
    Ob = O.basis()
    tform = [[int((x * y.conjugate()).reduced_trace()) for y in Ob] for x in Ob]
    trd = [int(x.reduced_trace()) for x in Ob]
    assert matrix(ZZ, tform).det() == r * r, 'the trace form of a maximal order has determinant r^2'
    alg = [int(x) for x in O.quaternion_algebra().invariants()]
    order = {'algebra_ij_squares': alg, 'basis': [[str(c) for c in x.coefficient_tuple()] for x in Ob],
             'trace_form': tform, 'trd': trd}
    out = {'r': r, 'label': label, 'a_invariants': [int(x) for x in E.a_invariants()], 'ap': ap,
           'analytic_rank': int(E.analytic_rank()), 'root_number': int(E.root_number()),
           'ideal_classes': h, 'types': types, 'conventions': conv, 'e_on_classes': [int(x) for x in e],
           'order': order}
    for t in types:
        print(t['type'], 'n_t', t['n_t'], 'e_f', t['e_f'], 'det3', t['det3'], flush=True)
    print('h =', h, 'T =', T, 'conventions', conv, 'rank', out['analytic_rank'], 'root number',
          out['root_number'], flush=True)
    with open(outp, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
