"""Exact ray class sums for Proposition 10.9, with the quaternion-to-lattice class map."""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

from sage.all import Matrix, NumberField, PolynomialRing, QQ, QuaternionAlgebra, ZZ, diagonal_matrix
from sage.all import gcd, identity_matrix, kronecker, pari, prod, vector


TARGETS = {
    53: {"control": (-2, -3, -7, -2)},
    353: {"A": (-2, 0, -4, -9), "B": (1, -4, -2, -4)},
    389: {"C": (-2, 0, 1, 7)},
}
LEVEL = 11
OPERATORS = (2, 3, 5, 7)


def integral_basis(rows):
    rational = Matrix(QQ, rows)
    denominator = rational.denominator()
    hnf = (denominator * rational).change_ring(ZZ).hermite_form(include_zero_rows=False)
    return hnf.change_ring(QQ) / denominator


def reduce_gram(gram):
    basis = Matrix(ZZ, gram.__pari__().qflllgram().sage())
    return basis.transpose() * gram * basis


def isometric(left, right):
    return str(left.__pari__().qfisom(right.__pari__()).type()) == "t_MAT"


def neighbours(gram, p):
    """Yield the p-neighbours from the isotropic projective lines."""
    for pivot in range(4):
        for tail in itertools.product(range(p), repeat=3 - pivot):
            point = vector(ZZ, (0,) * pivot + (1,) + tail)
            pairings = gram * point
            norm = point.dot_product(pairings) // 2
            if norm % p:
                continue
            j = next(i for i in range(4) if pairings[i] % p)
            inverse = pow(int(pairings[j] % p), -1, p)
            lifted = list(point)
            lifted[j] -= p * ((norm // p * inverse) % p)
            scaled_hyperplane = []
            for i in range(4):
                row = [0] * 4
                if i == j:
                    row[j] = p * p
                else:
                    row[i] = p
                    row[j] = -p * ((pairings[i] * inverse) % p)
                scaled_hyperplane.append(row)
            basis = Matrix(ZZ, scaled_hyperplane + [lifted]).hermite_form(include_zero_rows=False)
            assert abs(basis.det()) == p**4
            neighbour_gram = (basis * gram * basis.transpose()) / p**2
            yield reduce_gram(neighbour_gram.change_ring(ZZ))


class Genus:
    def __init__(self, d):
        self.d = d
        seed = Matrix(ZZ, [
            [2*d, d, 0, 0],
            [d, (LEVEL+d)//2, 0, 0],
            [0, 0, 2, 1],
            [0, 0, 1, (LEVEL+1)//2],
        ])
        self.grams = []
        self.buckets = {}
        self.hecke_rows = {}
        self.class_of(reduce_gram(seed), add=True)
        index = 0
        while index < len(self.grams):
            self.hecke_rows[2, index] = self.row(2, index, add=True)
            index += 1
        self.mass = sum(QQ(1) / G.__pari__().qfauto()[0].sage() for G in self.grams)
        expected_mass = QQ((LEVEL-1)**2 * sum(kronecker(d, a)*a*a for a in range(1, d))) / (384*d)
        print(f"d={d} classes={len(self.grams)} mass={self.mass} expected={expected_mass}", flush=True)
        assert self.mass == expected_mass

    def class_of(self, gram, *, add=False):
        signature = tuple(int(value) for value in gram.__pari__().qfrep(24, 1))
        bucket = self.buckets.get(signature, [])
        for index in bucket:
            if isometric(gram, self.grams[index]):
                return index
        if not add:
            raise ValueError(f"Gram matrix is missing in completed genus d={self.d}: {list(gram)}")
        index = len(self.grams)
        self.grams.append(gram)
        self.buckets.setdefault(signature, []).append(index)
        return index

    def row(self, p, index, *, add=False):
        key = (p, index)
        if key not in self.hecke_rows:
            row = Counter(self.class_of(G, add=add) for G in neighbours(self.grams[index], p))
            assert sum(row.values()) == 1 + p*p + (1 + kronecker(self.d, p))*p
            self.hecke_rows[key] = row
        return self.hecke_rows[key]

    def eigenspace(self, lambdas):
        size = len(self.grams)
        hecke_two = Matrix(QQ, size, size, {
            (i, j): n for i in range(size) for j, n in self.row(2, i).items()
        })
        space = (hecke_two - lambdas[0] * identity_matrix(QQ, size)).right_kernel().basis_matrix()
        dimensions = [space.nrows()]
        for p, eigenvalue in zip(OPERATORS[1:], lambdas[1:]):
            checked = set()
            while space.nrows() > 1:
                index = next((i for i in space.pivots() if i not in checked), None)
                if index is None:
                    index = next((i for i in range(size) if i not in checked), None)
                if index is None:
                    break
                checked.add(index)
                equation = -eigenvalue * space.column(index)
                for j, n in self.row(p, index).items():
                    equation += n * space.column(j)
                if not equation.is_zero():
                    annihilator = Matrix(QQ, [list(equation)]).right_kernel().basis_matrix()
                    space = annihilator * space
                    assert space.nrows() >= 1, (p, index, lambdas)
            dimensions.append(space.nrows())
        assert space.nrows() == 1, (self.d, lambdas, dimensions)
        values = space.row(0)
        values = (values.denominator() * values).change_ring(ZZ)
        values = values / gcd(list(values))
        if next(value for value in values if value) < 0:
            values = -values
        # Confirm the target eigenvalues on several rows of the resulting line.
        sample = list(dict.fromkeys([0, *[i for i, value in enumerate(values) if value][:4]]))
        for p, eigenvalue in zip(OPERATORS, lambdas):
            for index in sample:
                assert sum(n * values[j] for j, n in self.row(p, index).items()) == eigenvalue * values[index]
        return [int(value) for value in values], dimensions


class EmbeddedOrder:
    def __init__(self, d, m):
        self.d = d
        self.m = m
        z = PolynomialRing(QQ, "z").gen()
        self.field = NumberField(z*z - d, "w")
        self.w = self.field.gen()
        self.omega = (1 + self.w) / 2
        self.sigma = self.field.hom([-self.w], self.field)
        self.quat = QuaternionAlgebra(self.field, -1, -LEVEL)
        i, j, k = self.quat.gens()
        u = (1 + j) / 2
        h = i if m == 1 else (3*i+k)/2
        self.torus_generator = u**(-1)*h*u
        units = [self.quat(1), i, u, i*u]
        self.order_basis = units + [self.omega * elem for elem in units]
        self.order_det = abs(Matrix(QQ, [self.coordinates(q) for q in self.order_basis]).det())
        self.form = diagonal_matrix(QQ, [2*d, 2, 2*LEVEL, 2*LEVEL])

    def coordinates(self, quat):
        return tuple(
            c.polynomial()[i] for c in quat.coefficient_tuple() for i in (0, 1)
        )

    def from_coordinates(self, row):
        return self.quat([row[i] + self.w*row[i+1] for i in range(0, 8, 2)])

    def embed_coefficient_vector(self, coefficients):
        a, b, c, e = coefficients
        d, m = self.d, self.m
        real = a + (d-m)*c + (b + (d-3*m)*e)*self.w
        imaginary = b + (3*d-m)*e + 2*c*self.w
        return real + imaginary*self.torus_generator

    def sigma_bar(self, quat):
        return self.quat([self.sigma(c) for c in quat.conjugate().coefficient_tuple()])

    def lattice(self, ideal_coefficients, norm):
        # Locally at 3, 3a+n O_K is the conductor order. Away from 3 it is a.
        generators = [3*self.embed_coefficient_vector(row) for row in ideal_coefficients]
        generators += [self.quat(norm), self.quat(norm*self.omega)]
        ideal = integral_basis([self.coordinates(a*b) for a in generators for b in self.order_basis])
        assert abs(ideal.det()) == norm**2 * self.order_det
        basis = [self.from_coordinates(row) for row in ideal.rows()]
        conjugate = [self.sigma_bar(elem) for elem in basis]
        product = integral_basis([self.coordinates(a*b) for a in basis for b in conjugate])
        constraints = product.matrix_from_columns([0, 3, 5, 7])
        constraints = (constraints * constraints.denominator()).change_ring(ZZ)
        kernel = constraints.transpose().right_kernel().basis_matrix()
        fixed_basis = (kernel * product).matrix_from_columns([1, 2, 4, 6])
        gram = (fixed_basis * self.form * fixed_basis.transpose() / norm).change_ring(ZZ)
        assert gram.det() == self.d * LEVEL**2 and all(gram[i, i] % 2 == 0 for i in range(4))
        return reduce_gram(gram)


def ray_class_ideals(d, m):
    polynomial = pari(f"x^4-{2*(d-m)}*x^2+{(d+m)**2}")
    bnf = polynomial.bnfinit(1)
    assert int(bnf.bnfcertify()) == 1
    bnr = bnf.bnrinit(3, 1)
    cyclic = [int(c) for c in pari("a->a.cyc")(bnr)]
    generators = list(pari("a->a.gen")(bnr))
    assert len(cyclic) == len(generators)
    print(f"d={d} m={m} ray invariants={cyclic} count={prod(cyclic)}", flush=True)
    powers = [
        [bnf.idealpow(ideal, e) for e in range(order)]
        for order, ideal in zip(cyclic, generators)
    ]
    seen = set()
    for exponents in itertools.product(*(range(order) for order in cyclic)):
        ideal = bnf.idealhnf(1)
        for column, e in zip(powers, exponents):
            ideal = bnf.idealmul(ideal, column[e])
        integral = ideal.sage()
        if integral.denominator() != 1:
            assert integral.denominator() % 3
            ideal = bnf.idealhnf(pari(integral * integral.denominator()))
        check = tuple(int(c) for c in bnr.bnrisprincipal(ideal, 0))
        assert check == exponents and check not in seen
        seen.add(check)
        norm = int(bnf.idealnorm(ideal))
        assert norm > 0 and norm % 3
        coefficients = []
        for column in ideal:
            as_polynomial = bnf.nfbasistoalg(column).lift()
            coefficients.append([QQ(as_polynomial.polcoef(i).sage()) for i in range(4)])
        yield exponents, norm, coefficients
    assert len(seen) == prod(cyclic)


def compute(d, choices, output):
    start = time.perf_counter()
    k_bnf = pari(f"x^2-{d}").bnfinit(1)
    assert int(k_bnf.bnfcertify()) == 1
    assert int(pari("a->a.no")(k_bnf.bnrinit(pari("[1,[1,1]]"), 0))) == 1
    genus = Genus(d)
    vectors = {}
    lines = {}
    for label, lambdas in TARGETS[d].items():
        values, dimensions = genus.eigenspace(lambdas)
        print(f"d={d} line={label} dimensions={dimensions}", flush=True)
        vectors[label] = values
        lines[label] = {"lambdas": lambdas, "dimensions": dimensions, "values": values}
    periods = {}
    for m in choices:
        order = EmbeddedOrder(d, m)
        summands = []
        class_weights = Counter()
        for exponents, norm, coefficients in ray_class_ideals(d, m):
            gram = order.lattice(coefficients, norm)
            index = genus.class_of(gram)
            sign = 1 if norm % 3 == 1 else -1
            class_weights[index] += sign
            summands.append({"ray_class": exponents, "norm": norm, "class": index, "sign": sign,
                             "power_basis": [[str(v) for v in row] for row in coefficients],
                             "gram": [[int(v) for v in row] for row in gram.rows()]})
        assert sum(class_weights.values()) == 0
        values = {label: sum(v[index]*n for index, n in class_weights.items())
                  for label, v in vectors.items()}
        print(f"d={d} m={m} periods={values} elapsed={time.perf_counter()-start:.1f}s", flush=True)
        periods[m] = {"values": values, "class_weights": class_weights, "summands": summands}
    result = {
        "d": d,
        "r": LEVEL,
        "mass": str(genus.mass),
        "classes": [[[int(x) for x in row] for row in G.rows()] for G in genus.grams],
        "lines": lines,
        "periods": periods,
    }
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    d = int(sys.argv[1])
    choices = tuple(int(m) for m in sys.argv[2].split(":"))
    assert choices and set(choices) <= {1, 5}
    compute(d, choices, Path(sys.argv[3]))
