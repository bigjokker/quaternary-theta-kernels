"""Rebuild each ideal-to-lattice assignment in Proposition 10.9 with Python.

The supplied ray representatives and the fact that they exhaust the ray group
come from Sage/PARI. Independently check that each is an integral ideal of
the claimed index, construct its fixed lattice and identify its isometry class.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from lattice import det, isometric, lll

RAY = {53: {1:(12,), 5:(8,8)}, 353: {1:(16,2), 5:(40,2,2)},
       389: {1:(44,), 5:(32,2,2)}}


def check(test, msg):
    if not test:
        raise ValueError(msg)


def row_basis(rows):
    """Upper triangular basis of the full-rank integer row span.

    Euclidean row operations are unimodular. With the constrained columns
    placed first, the bottom rows therefore span the full integral kernel.
    """
    a = [list(row) for row in rows]
    n = len(a[0])
    for j in range(n):
        for k in range(j+1, len(a)):
            while a[k][j]:
                q = a[j][j] // a[k][j]
                a[j], a[k] = a[k], [x-q*y for x,y in zip(a[j], a[k])]
        check(a[j][j] != 0, 'rank')
        if a[j][j] < 0:
            a[j] = [-x for x in a[j]]
        for i in range(j):
            q = a[i][j] // a[j][j]
            if q:
                a[i] = [x-q*y for x,y in zip(a[i], a[j])]
    return a[:n]


def volume(b):
    return prod(r[i] for i,r in enumerate(b))


def integral_ideal(term, d, m):
    # theta = w + h, w^2=d and h^2=-m. The quadratic field discriminants
    # d and -4m are coprime, so an integral basis is 1,omega,h,omega*h.
    check(len(term['power_basis']) == 4, 'ideal basis size')
    rows = []
    for row in term['power_basis']:
        a,b,c,e = map(F, row)
        x, y = a+(d-m)*c, b+(d-3*m)*e
        z, t = b+(3*d-m)*e, 2*c
        coords = [x-y, 2*y, z-t, 2*t]
        check(all(v.denominator == 1 for v in coords), 'nonintegral ideal')
        rows.append(list(map(int, coords)))
    basis = row_basis(rows)
    check(volume(basis) == term['norm'] and term['norm'] % 3, 'ideal norm')
    g = (d-1)//4
    closure = list(basis)
    for a,b,c,e in basis:
        closure.extend([[b*g,a+b,e*g,c+e], [-m*c,-m*e,a,b]])
    check(row_basis(closure) == basis, 'ideal is not closed under omega and h')
    return basis


def mul(x, y, d):
    # Quaternion algebra i^2=-1, j^2=-11. Each coordinate in Q(w)
    # is stored as its two coefficients on 1,w.
    a,b,c,e = [x[k:k+2] for k in range(0,8,2)]
    f,g,h,k = [y[t:t+2] for t in range(0,8,2)]

    def pair(u,v):
        return u[0]*v[0]+d*u[1]*v[1], u[0]*v[1]+u[1]*v[0]

    def combine(*terms):
        return tuple(sum(r*z[t] for r,z in terms) for t in (0,1))

    return (combine((1,pair(a,f)),(-1,pair(b,g)),(-11,pair(c,h)),(-11,pair(e,k))) +
            combine((1,pair(a,g)),(1,pair(b,f)),(11,pair(c,k)),(-11,pair(e,h))) +
            combine((1,pair(a,h)),(1,pair(c,f)),(1,pair(e,g)),(-1,pair(b,k))) +
            combine((1,pair(a,k)),(1,pair(e,f)),(1,pair(b,h)),(-1,pair(c,g))))


def fixed_gram(term,d,m):
    n = term['norm']
    # Relative to 1,i,j,ij, u=(1+j)/2. Conjugating i and (3i+ij)/2
    # by u gives h = (-5i+ij)/6 and (-13i-ij)/6 respectively.
    h0,h1 = {1:(-5,1),5:(-13,-1)}[m]
    # Generators of 3*a + n*O_K, all scaled by four.
    generators = []
    for a,b,c,e in integral_ideal(term,d,m):
        generators.append([6*(2*a+b),6*b,h0*(2*c+e),h0*e,0,0,h1*(2*c+e),h1*e])
    generators += [[4*n,0]+[0]*6, [2*n,2*n]+[0]*6]
    # Order basis 1,i,u,iu and their omega multiples, also scaled by four.
    first = [[4,0,0,0,0,0,0,0], [0,0,4,0,0,0,0,0],
             [2,0,0,0,2,0,0,0], [0,0,2,0,0,0,2,0]]
    order = first + [[x//2 for x in row[::2] for _ in range(2)] for row in first]
    ideal = row_basis(mul(x,y,d) for x in generators for y in order)
    check(volume(ideal) == n*n*volume(row_basis(order))*4**8, 'quaternion ideal index')

    conjugates = [(a,-b,-c,e,-f,g,-h,k) for a,b,c,e,f,g,h,k in ideal]
    indices = (0,3,5,7,1,2,4,6)
    rows = []
    for x,y in product(ideal,conjugates):
        z = mul(x,y,d)
        rows.append([z[i] for i in indices])
    fixed = [r[4:] for r in row_basis(rows)[4:]]
    # Products were scaled by 16^2. Squared lengths divide by 16^4.
    def entry(x,y):
        value = sum(a*b*c for a,b,c in zip(x,y,(2*d,2,22,22)))
        q,r = divmod(value,n*16**4)
        check(r == 0,'nonintegral form')
        return q
    gram = [[entry(x,y) for x in fixed] for y in fixed]
    check(det(gram)==121*d and all(gram[i][i]%2==0 for i in range(4)), 'Gram invariants')
    return lll(gram)[0]


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    count = 0
    for d, sizes in RAY.items():
        data = json.loads((HERE/f'data/s2_toric_{d}.json').read_text(encoding='utf8'))
        check((data['d'],data['r']) == (d,11),'genus')
        for m, bounds in sizes.items():
            rec = data['periods'][str(m)]
            box = set(product(*(range(k) for k in bounds)))
            weights = Counter()
            for term in rec['summands']:
                ray = tuple(term['ray_class'])
                box.remove(ray)
                gram = fixed_gram(term,d,m)
                j = term['class']
                check(0 <= j < len(data['classes']), 'class index')
                check(isometric(gram,term['gram']) and isometric(gram,data['classes'][j]),
                      ('class assignment',d,m,ray,j))
                sign = {1:1,2:-1}[term['norm']%3]
                check(sign == term['sign'], 'norm character')
                weights[j] += sign
                count += 1
            check(not box, 'missing representative')
            check(dict(weights) == {int(k):v for k,v in rec['class_weights'].items()}, 'class weights')
            print('PASS', d, m, len(rec['summands']), 'ideal and lattice checks', flush=True)
    check(count == 440, count)
    print(count, 'assignments verified.')


if __name__ == '__main__':
    main()
