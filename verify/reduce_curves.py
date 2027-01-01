"""Exact checks of the reduction claims for the six curves of Table 5 (standard library only).
Pure Python (fractions only). Written without reading the package's check_curves.py.
Usage: python -I -B reduce_curves.py OUT.json
"""
import sys, json
from pathlib import Path
if not __debug__:
    raise RuntimeError('Run without -O')
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_curves import read_table
from fractions import Fraction as Fr

# ---------- K = Q(w), w^2 = d ----------
class K:
    __slots__ = ("a", "b", "d")
    def __init__(s, a, b=0, d=None):
        s.a = Fr(a); s.b = Fr(b); s.d = d
    def _c(s, o):
        return o if isinstance(o, K) else K(o, 0, s.d)
    def __add__(s, o): o = s._c(o); return K(s.a + o.a, s.b + o.b, s.d)
    __radd__ = __add__
    def __sub__(s, o): o = s._c(o); return K(s.a - o.a, s.b - o.b, s.d)
    def __rsub__(s, o): return s._c(o) - s
    def __neg__(s): return K(-s.a, -s.b, s.d)
    def __mul__(s, o): o = s._c(o); return K(s.a*o.a + s.d*s.b*o.b, s.a*o.b + s.b*o.a, s.d)
    __rmul__ = __mul__
    def norm(s): return s.a*s.a - s.d*s.b*s.b
    def inv(s):
        n = s.norm(); assert n != 0
        return K(s.a/n, -s.b/n, s.d)
    def __truediv__(s, o): return s * s._c(o).inv()
    def __eq__(s, o): o = s._c(o); return s.a == o.a and s.b == o.b
    def iszero(s): return s.a == 0 and s.b == 0
    def __repr__(s): return "(%s)+(%s)w" % (s.a, s.b)

def mk(d):
    def e(a, b=0, den=1):
        return K(Fr(a, den), Fr(b, den), d)
    return e

# ---------- curves, transcribed from the TeX table (tab:curves) ----------
def curves():
    out = []
    e = mk(5)
    out.append((1, 5, 389, [e(0), e(3, 1, 2), e(1), e(-39, 7, 2), e(29, -33, 2)],
                (e(-7, 1, 2), e(11, -3, 2)), (e(-5, -1, 2), e(11, -3, 2))))
    e = mk(157)
    out.append((2, 157, 19, [e(1, 1, 2), e(-3, -1, 2), e(0), e(-420033, 33523, 2), e(-106843163, 8527013, 2)],
                (e(400569, -32067, 1058), e(78700249, -6273331, 24334)), (e(2015, -161, 2), e(-79595, 6353, 2))))
    out.append((3, 157, 19, [e(3, 1, 2), e(1), e(3, 1, 2), e(30, 2), e(71, 5)],
                (e(44, -4), e(-699, 59, 2)), (e(-2), e(7, 1, 2))))
    out.append((4, 157, 19, [e(3, 1, 2), e(-1), e(1), e(3558, -279), e(3328500, -265635)],
                (e(-97, 7, 2), e(-1248, 101)), (e(1950, -156), e(253529, -20231, 2))))
    out.append((5, 157, 19, [e(1, 1, 2), e(0), e(3, 1, 2), e(-194999, 15564), e(-45120022, 3600973)],
                (e(1451, -116), e(161185, -12863, 2)), (e(7819, -629, 18), e(486011, -38755, 54))))
    e = mk(257)
    out.append((6, 257, 11, [e(1), e(0), e(0), e(-28295, -1765, 2), e(1829595, 114127, 2)],
                (e(48, 3), e(-32, -2)), (e(-171, -13, 2), e(-449, -37, 2))))
    return out

def invariants(a):
    a1, a2, a3, a4, a6 = a
    b2 = a1*a1 + 4*a2; b4 = 2*a4 + a1*a3; b6 = a3*a3 + 4*a6
    b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
    c4 = b2*b2 - 24*b4
    c6 = -b2*b2*b2 + 36*b2*b4 - 216*b6
    disc = -b2*b2*b8 - 8*b4*b4*b4 - 27*b6*b6 + 9*b2*b4*b6
    return c4, c6, disc

def on_curve(a, P):
    a1, a2, a3, a4, a6 = a; x, y = P
    return (y*y + a1*x*y + a3*y - (x*x*x + a2*x*x + a4*x + a6)).iszero()

# ---------- group law over a field (generic, ops supplied) ----------
def add(a, P, Q, F):
    # P, Q: None = infinity, or (x, y); F: field ops dict
    if P is None: return Q
    if Q is None: return P
    a1, a2, a3, a4, a6 = a
    x1, y1 = P; x2, y2 = Q
    sub, mul, inv, eq, zero = F['sub'], F['mul'], F['inv'], F['eq'], F['zero']
    if eq(x1, x2):
        # P = -Q ?
        if eq(F['add'](F['add'](y1, y2), F['add'](mul(a1, x2), a3)), zero):
            return None
        num = F['add'](F['add'](F['add'](mul(F['c'](3), mul(x1, x1)), mul(F['c'](2), mul(a2, x1))), a4), F['neg'](mul(a1, y1)))
        den = F['add'](F['add'](mul(F['c'](2), y1), mul(a1, x1)), a3)
        lam = mul(num, inv(den))
    else:
        lam = mul(sub(y2, y1), inv(sub(x2, x1)))
    nu = sub(y1, mul(lam, x1))
    x3 = sub(sub(sub(F['add'](mul(lam, lam), mul(a1, lam)), a2), x1), x2)
    y3 = sub(F['neg'](mul(F['add'](lam, a1), x3)), F['add'](nu, a3))
    return (x3, y3)

def mult(a, n, P, F):
    R = None; B = P
    while n:
        if n & 1: R = add(a, R, B, F)
        B = add(a, B, B, F); n >>= 1
    return R

# ---------- fields: K itself, F_p (degree-one prime w -> s), F_{p^2} (inert) ----------
def field_K(d):
    return {'add': lambda u, v: u + v, 'sub': lambda u, v: u - v, 'mul': lambda u, v: u * v,
            'inv': lambda u: u.inv(), 'eq': lambda u, v: u == v, 'zero': K(0, 0, d), 'neg': lambda u: -u,
            'c': lambda n: K(n, 0, d)}

def _rq(q, p):
    n, m = q.numerator, q.denominator
    assert m % p != 0, "denominator divisible by p"
    return n * pow(m, -1, p) % p

def tau_coords(z):
    # z = a + b w = (a - b) + (2b) tau, tau = (1 + w)/2
    return z.a - z.b, 2 * z.b

def tau_root(d, p, s=None):
    # roots t0 of t^2 - t - (d-1)/4 mod p; if s (w mod p, p odd) is given, return (1+s)/2
    m = (d - 1) // 4
    if s is not None:
        return (1 + s) * pow(2, -1, p) % p
    return [t for t in range(p) if (t*t - t - m) % p == 0]

def red_fp(z, p, t0):
    A, B = tau_coords(z)
    return (_rq(A, p) + _rq(B, p) * t0) % p

def field_fp(p):
    return {'add': lambda u, v: (u + v) % p, 'sub': lambda u, v: (u - v) % p, 'mul': lambda u, v: (u * v) % p,
            'inv': lambda u: pow(u, -1, p), 'eq': lambda u, v: u % p == v % p, 'zero': 0, 'neg': lambda u: (-u) % p,
            'c': lambda n: n % p}

def red_fp2(z, p):
    A, B = tau_coords(z)
    return (_rq(A, p), _rq(B, p))

def field_fp2(p, d):
    m = ((d - 1) // 4) % p
    def mul(u, v): return ((u[0]*v[0] + m*u[1]*v[1]) % p, (u[0]*v[1] + u[1]*v[0] + u[1]*v[1]) % p)
    def inv(u):
        # brute force (fields are tiny)
        for x in range(p):
            for y in range(p):
                if mul(u, (x, y)) == (1, 0):
                    return (x, y)
        raise ZeroDivisionError
    return {'add': lambda u, v: ((u[0]+v[0]) % p, (u[1]+v[1]) % p), 'sub': lambda u, v: ((u[0]-v[0]) % p, (u[1]-v[1]) % p),
            'mul': mul, 'inv': inv, 'eq': lambda u, v: u[0] % p == v[0] % p and u[1] % p == v[1] % p,
            'zero': (0, 0), 'neg': lambda u: ((-u[0]) % p, (-u[1]) % p), 'c': lambda n: (n % p, 0)}

def fpow(F, u, e):
    r = F['c'](1); b = u
    while e:
        if e & 1: r = F['mul'](r, b)
        b = F['mul'](b, b); e >>= 1
    return r

def count_points(ar, F, elems):
    a1, a2, a3, a4, a6 = ar
    mul, add_, sub, eq = F['mul'], F['add'], F['sub'], F['eq']
    q = len(elems)
    two = F['c'](2)
    odd = not eq(two, F['zero'])
    n = 1
    if odd:
        inv4 = F['inv'](F['c'](4))
        one = F['c'](1)
        for x in elems:
            rhs = add_(add_(add_(mul(mul(x, x), x), mul(a2, mul(x, x))), mul(a4, x)), a6)
            lin = add_(mul(a1, x), a3)
            t = add_(rhs, mul(mul(lin, lin), inv4))
            if eq(t, F['zero']):
                n += 1
            else:
                n += 2 if eq(fpow(F, t, (q - 1) // 2), one) else 0
        return n
    for x in elems:
        rhs = add_(add_(add_(mul(mul(x, x), x), mul(a2, mul(x, x))), mul(a4, x)), a6)
        lin = add_(mul(a1, x), a3)
        for y in elems:
            if eq(add_(mul(y, y), mul(lin, y)), rhs):
                n += 1
    return n

def sqrt_mod(d, p):
    for s in range(p):
        if (s*s - d) % p == 0:
            return s
    return None

def hensel_root(d, p, s, k):
    # lift s with s^2 = d mod p to mod p^k
    m = p
    while m < p**k:
        m2 = min(m*m, p**k)
        s = (s - (s*s - d) * pow(2*s, -1, m2)) % m2
        m = m2
    assert (s*s - d) % (p**k) == 0
    return s

def val_at(z, p, s, k=40):
    # valuation of z = a + b w at the prime (p, w - s) (p odd, p not dividing d)
    if z.iszero(): return None
    sk = hensel_root(z.d, p, s, k)
    def vq(q):
        n, m = q.numerator, q.denominator
        v = 0
        while m % p == 0: m //= p; v -= 1
        return n, m, v
    na, ma, va = vq(z.a); nb, mb, vb = vq(z.b)
    # z = na/ma p^va + nb/mb p^vb w; scale by p^t to be integral
    t = -min(va, vb, 0)
    M = p**k
    A = na * pow(ma, -1, M) * pow(p, va + t, M) % M if va + t >= 0 else None
    B = nb * pow(mb, -1, M) * pow(p, vb + t, M) % M if vb + t >= 0 else None
    val = (A + B * sk) % M
    if val == 0: return ">=%d" % (k - t)
    v = 0
    while val % p == 0: val //= p; v += 1
    return v - t

def node_type(ar, p, t0):
    # multiplicative reduction at the degree-one prime (p, tau - t0), p odd: 'split' or 'nonsplit'
    a1, a2, a3, a4, a6 = [red_fp(c, p, t0) for c in ar]
    for x0 in range(p):
        for y0 in range(p):
            f = (y0*y0 + a1*x0*y0 + a3*y0 - x0**3 - a2*x0*x0 - a4*x0 - a6) % p
            fx = (a1*y0 - 3*x0*x0 - 2*a2*x0 - a4) % p
            fy = (2*y0 + a1*x0 + a3) % p
            if f == 0 and fx == 0 and fy == 0:
                B = a1; C = (-(3*x0 + a2)) % p
                disc = (B*B - 4*C) % p   # tangent cone Y^2 + a1 X Y - (3 x0 + a2) X^2, C = -(3 x0 + a2)
                assert disc != 0, "cusp"
                return 'split' if pow(disc, (p-1)//2, p) == 1 else 'nonsplit'
    raise AssertionError("no singular point found")

def is_good_deg1(disc, p, t0):
    return red_fp(disc, p, t0) != 0

def group_deg1(ar, p, t0):
    F = field_fp(p)
    arr = [red_fp(c, p, t0) for c in ar]
    return F, arr, count_points(arr, F, list(range(p)))

def group_inert(ar, p, d):
    F = field_fp2(p, d)
    arr = [red_fp2(c, p) for c in ar]
    elems = [(u, v) for u in range(p) for v in range(p)]
    return F, arr, count_points(arr, F, elems)

def image_mod2(arr, F, n, pts_red):
    # n = 2 * odd: T -> (n/2) T lands in E[2] of order 2; image bit = 1 iff nonzero
    assert n % 2 == 0 and (n // 2) % 2 == 1, "order not twice an odd number: %d" % n
    return [0 if mult(arr, n // 2, T, F) is None else 1 for T in pts_red]

def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v

def main():
    res = {}
    printed = list(read_table())
    inputs = curves()
    assert len(inputs) == len(printed) == 6
    for (i, d, r, acoef, P, Q), (j, discfield, level, table) in zip(inputs, printed):
        assert (i,d,r) == (j,discfield,level)
        assert [list(row) for row in [acoef,P,Q]] == [[K(z.a,z.b,d) for z in row] for row in table]
        rec = {'d': d, 'r': r}
        assert on_curve(acoef, P) and on_curve(acoef, Q)
        c4, c6, disc = invariants(acoef)
        rec['disc_norm'] = str(disc.norm()); rec['disc_norm_factor_r'] = vp(abs(disc.norm().numerator), r)
        rec['c4_norm'] = str(c4.norm()); rec['c4_norm_div_r'] = (c4.norm().numerator % r == 0)
        rec['integral_model'] = all(c.a.denominator in (1, 2) and (c.a - c.b).denominator == 1 and (2*c.b).denominator == 1 for c in acoef)
        rs = sqrt_mod(d % r, r)
        rec['at_r'] = []
        for s in sorted({rs, (-rs) % r}):
            t0 = tau_root(d, r, s)
            rec['at_r'].append({'w_mod_r': s, 'v_disc': val_at(disc, r, s), 'v_c4': val_at(c4, r, s), 'type': node_type(acoef, r, t0)})
        def aq_deg1(p, t0):
            if not is_good_deg1(disc, p, t0):
                return ('split' if node_type(acoef, p, t0) == 'split' else 'nonsplit'), None
            F, arr, n = group_deg1(acoef, p, t0)
            return p + 1 - n, n
        lam = {}; counts = {}
        for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89]:
            if p == r or d % p == 0: continue
            roots = tau_root(d, p)
            if roots:
                out = []
                for t0 in roots:
                    out.append((t0,) + aq_deg1(p, t0))
                if len(roots) == 1: raise AssertionError("ramified?")
                if all(isinstance(o[1], int) for o in out):
                    lam[p] = out[0][1] * out[1][1]
                counts[p] = {'tau_mod_p': [o[0] for o in out], 'a_q': [o[1] for o in out], 'n': [o[2] for o in out]}
            else:
                F, arr, n = group_inert(acoef, p, d)
                if red_fp2(disc, p) == (0, 0):
                    counts[p] = {'inert': True, 'bad': True}; continue
                lam[p] = p*p + 1 - n; counts[p] = {'inert': True, 'n': n}
        rec['lambda'] = lam; rec['counts'] = counts
        res['E%d' % i] = (rec, acoef, P, Q, disc)
        print(ascii("E%d base done" % i), flush=True)

    # ---- specific claims ----
    claims = {}
    def spec(i, p, t0):
        rec, acoef, P, Q, disc = res['E%d' % i]
        assert is_good_deg1(disc, p, t0)
        F, arr, n = group_deg1(acoef, p, t0)
        Pr = (red_fp(P[0], p, t0), red_fp(P[1], p, t0)); Qr = (red_fp(Q[0], p, t0), red_fp(Q[1], p, t0))
        return {'p': p, 'tau_mod_p': t0, 'n': n, 'image': image_mod2(arr, F, n, [Pr, Qr]) if n % 4 == 2 else None}
    def spec_w(i, p, s):  # prime given by w -> s
        rec = res['E%d' % i][0]
        return spec(i, p, tau_root(rec['d'], p, s))
    def spec_tau(i, p, t):  # prime given by (1+w)/2 -> t
        return spec(i, p, t % p)
    def inert_n(i, p):
        rec, acoef, P, Q, disc = res['E%d' % i]
        return group_inert(acoef, p, rec['d'])[2]
    claims['E1'] = {'inert_orders_2_3_7': [inert_n(1, 2), inert_n(1, 3), inert_n(1, 7)],
                    'indep': [spec_tau(1, 29, 6), spec_tau(1, 31, 13)]}
    claims['E2'] = {'inert_orders_2_5': [inert_n(2, 2), inert_n(2, 5)], 'indep': [spec_tau(2, 3, 1), spec_tau(2, 11, 3)]}
    claims['E3'] = {'inert_orders_2_5': [inert_n(3, 2), inert_n(3, 5)], 'indep': [spec_tau(3, 3, 1), spec_tau(3, 11, 3)]}
    claims['E4'] = {'orders_above_3': [spec_tau(4, 3, t)['n'] for t in tau_root(157, 3)],
                    'orders_above_11': [spec_tau(4, 11, t)['n'] for t in tau_root(157, 11)],
                    'indep': [spec_tau(4, 11, 9), spec_tau(4, 31, 20)]}
    claims['E5'] = {'indep': [spec_w(5, 11, 5), spec_w(5, 31, 23)], 'order_w1_13': spec_w(5, 13, 1)['n']}
    claims['E6'] = {'inert_orders_3_5_7': [inert_n(6, 3), inert_n(6, 5), inert_n(6, 7)],
                    'indep': [spec_w(6, 13, 6), spec_w(6, 113, 12)]}
    # E1: P = 3R
    rec, acoef, P, Q, disc = res['E1']
    e = mk(5); Rpt = (e(-1, -3, 2), e(1, 1, 2))
    assert on_curve(acoef, Rpt)
    claims['E1']['P_equals_3R'] = (mult(acoef, 3, Rpt, field_K(5)) == None) is False and \
        all(u == v for u, v in zip(mult(acoef, 3, Rpt, field_K(5)), P))
    # torsion bound: t divides prod over primes l of l^{min over v of (v_l(#E(k_v)) if l != char(v) else inf)}
    def torsion_bound(orders):  # orders: list of (char, n)
        primes = set()
        for c, n in orders:
            m = n; q = 2
            while q * q <= m:
                while m % q == 0: primes.add(q); m //= q
                q += 1
            if m > 1: primes.add(m)
        t = 1
        for l in sorted(primes):
            ex = min(vp(n, l) for c, n in orders if c != l) if any(c != l for c, n in orders) else None
            if ex is None: return None
            t *= l ** ex
        return t
    tb = {}
    tb['E1'] = torsion_bound([(2, claims['E1']['inert_orders_2_3_7'][0]), (3, claims['E1']['inert_orders_2_3_7'][1]), (7, claims['E1']['inert_orders_2_3_7'][2])])
    tb['E2'] = torsion_bound([(2, claims['E2']['inert_orders_2_5'][0]), (5, claims['E2']['inert_orders_2_5'][1])])
    tb['E3'] = torsion_bound([(2, claims['E3']['inert_orders_2_5'][0]), (5, claims['E3']['inert_orders_2_5'][1])])
    tb['E4'] = torsion_bound([(3, n) for n in claims['E4']['orders_above_3']] + [(11, n) for n in claims['E4']['orders_above_11']])
    tb['E5'] = torsion_bound([(13, claims['E5']['order_w1_13']), (11, claims['E5']['indep'][0]['n']), (31, claims['E5']['indep'][1]['n'])])
    tb['E6'] = torsion_bound([(3, claims['E6']['inert_orders_3_5_7'][0]), (5, claims['E6']['inert_orders_3_5_7'][1]), (7, claims['E6']['inert_orders_3_5_7'][2])])
    out = {'curves': {k: v[0] for k, v in res.items()}, 'claims': claims, 'torsion_bound': tb}
    assert all(b == 1 for b in tb.values()) and claims['E1']['P_equals_3R']
    assert claims['E5']['order_w1_13'] == 17 and claims['E6']['inert_orders_3_5_7'] == [15,25,52]
    expected = [(1,-2,-5,-9), (1,-2,7,-3), (-1,0,-1,-13), (-1,0,-1,-1), (1,-5,1,-2)]
    for i, power in enumerate([2,3,3,3,5,5], 1):
        c = out['curves'][f'E{i}']
        assert c['integral_model'] and abs(int(c['disc_norm'])) == c['r']**power
        assert len(c['at_r']) == 2 and sum(row['v_disc'] for row in c['at_r']) == power
        assert all(row['v_c4']==0 and row['type']==('split' if i==1 else 'nonsplit') for row in c['at_r'])
        if i > 1:
            assert tuple(c['lambda'][p] for p in [2,3,5,7]) == expected[i-2]
    with open(sys.argv[1], 'x', encoding='ascii') as f:
        json.dump(out, f, indent=1, default=str)
    print(ascii(json.dumps(claims, default=str)))
    print(ascii(json.dumps(tb)))

if __name__ == '__main__':
    main()
