"""Certificate that the joint eigenspaces of Computation 10.5(3) and (5) at (157,19) and (257,11) are lines.
Usage: python -I -B verify/eigenlines.py
Reuses the package's neighbour and genus routines; the matrices and nullity bounds are computed here.
The nullity of an integer system over F_q bounds its nullity over Q from above."""
import sys, time
from fractions import Fraction as F
from pathlib import Path
if not __debug__:
    raise RuntimeError('Run without -O')
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lattice import genus_by_neighbours, neighbours, lll, invariant, isometric, aut_order, zeta_K_minus_one
from law_check import seed_gram

Q = 1009
LINES = {(157, 19): [(1, -2, -5, -9), (1, -2, 7, -3), (-1, 0, -1, -13), (-1, 0, -1, -1)],
         (257, 11): [(1, -5, 1, -2)]}

def split(d, p):
    return d % 8 == 1 if p == 2 else pow(d, (p - 1) // 2, p) == 1

def hecke(classes, invs, p):
    rows = []
    for i, G in enumerate(classes):
        row = {}
        for Gn in neighbours(G, p):
            Gr = lll(Gn)[0]
            iv = invariant(Gr)
            js = [j for j in range(len(classes)) if invs[j] == iv and isometric(classes[j], Gr)]
            assert len(js) == 1, (p, i, len(js))
            row[js[0]] = row.get(js[0], 0) + 1
        rows.append(row)
    return rows

def echelon_mod(rows, n):
    basis = {}
    for r in rows:
        v = {i: a % Q for i, a in r.items() if a % Q}
        while v:
            k = min(v)
            if k not in basis:
                b = pow(v[k], -1, Q)
                basis[k] = {j: a * b % Q for j, a in v.items()}
                break
            m = v[k]
            for j, c in basis[k].items():
                t = (v.get(j, 0) - m * c) % Q
                if t:
                    v[j] = t
                else:
                    v.pop(j, None)
    return basis

def exact_witness(echelon, rows, n):
    # The modular nullspace has dimension one. Lift candidates by trying
    # all possible scalings. Accept only an exact integral solution.
    free, = set(range(n)) - echelon.keys()
    v = [0] * n
    v[free] = 1
    for i in sorted(echelon, reverse=True):
        v[i] = -sum(c * v[j] for j,c in echelon[i].items() if i != j) % Q
    for scale in range(1, Q//2 + 1):
        w = [(x * scale + Q//2) % Q - Q//2 for x in v]
        if any(w) and all(sum(w[j] * c for j,c in row.items()) == 0 for row in rows):
            return w
    raise ValueError('No exact integral witness recovered')

def main():
    t0 = time.time()
    for (d, r), lines in LINES.items():
        classes, T2 = genus_by_neighbours(seed_gram(d, r), 2)
        n = len(classes)
        assert n == {157:356, 257:316}[d]
        assert all(sum(row)==((2+1)**2 if split(d,2) else 5) for row in T2)
        mass = sum(F(1, aut_order(G)) for G in classes)
        assert mass == F((r - 1) ** 2, 16) * zeta_K_minus_one(d), (d, r, 'mass')
        invs = [invariant(G) for G in classes]
        T = {2: [{j: c for j, c in enumerate(row) if c} for row in T2]}
        print('genus', (d, r), 'classes', n, 'mass', mass, 'time', round(time.time() - t0, 1), flush=True)
        for lam in lines:
            eq, dims = [], []
            for p, e in zip((2, 3, 5, 7), lam):
                if p not in T:
                    T[p] = hecke(classes, invs, p)
                    deg = (p + 1) ** 2 if split(d, p) else p * p + 1
                    assert all(sum(row.values()) == deg for row in T[p]), (p, 'degree')
                    print('  built T_%d, degree %d, time %.1f' % (p, deg, time.time() - t0), flush=True)
                for i in range(n):
                    row = dict(T[p][i]); row[i] = row.get(i, 0) - e
                    eq.append(row)
                if dims and dims[-1] == 1:
                    dims.append(1)
                else:
                    basis = echelon_mod(eq, n)
                    dims.append(n - len(basis))
            assert dims[-1] == 1
            w = exact_witness(basis, eq, n)
            print('  exact eigenvector, nonzero coordinates', sum(x != 0 for x in w))
            print('  eigenvalues', lam, 'nullity bounds over F_%d after p = 2,3,5,7:' % Q, dims, flush=True)
            assert dims[-1] == 1, (d, r, lam, dims)
        if 3 in T:
            A, B = T[2], T[3]
            def mul(X, Y):
                out = []
                for row in X:
                    acc = {}
                    for j, c in row.items():
                        for k, e in Y[j].items():
                            acc[k] = (acc.get(k, 0) + c * e) % Q
                    out.append({k: v for k, v in acc.items() if v})
                return out
            assert mul(A, B) == mul(B, A), 'commute'
            print('  T_2 T_3 = T_3 T_2 mod', Q, flush=True)
    print('PASS all five lines; total time %.1f s' % (time.time() - t0))

if __name__ == '__main__':
    main()
