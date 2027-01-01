"""A second 2-Selmer computation for the six curves of Table 5 (Sage with PARI; class groups certified).
Route (different from the package's descent.py / descent_odd.py):
  * L(S,2) from PARI bnfunits (S-unit group) of the certified bnf of L; h(L) odd is asserted;
  * the norm map by Sage relative-field norms;
  * local images at every place of S (finite and real) from GLOBAL sample points x in K, with
    local squareness of f(x) decided by an exact test (valuation parity, Euler criterion at odd p,
    a residue search modulo 8 above 2), and real places by interval signs; no p-adic field arithmetic,
    no 2-torsion roots;
  * the expected local dimension from the splitting of v in L (no p-adic root finding).
Usage (Sage python): selmer_own.py OUT.json
"""
import sys, json, itertools
from pathlib import Path
if not __debug__:
    raise RuntimeError('Run without -O')
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_curves import read_table
from sage.all import (QQ, ZZ, GF, NumberField, EllipticCurve, polygen, pari, Matrix, vector,
                      VectorSpace, RealIntervalField, proof)

proof.all(True)

TABLE = [
    (1, 5, 389, [(0, 0, 1), (3, 1, 2), (1, 0, 1), (-39, 7, 2), (29, -33, 2)],
     [((-7, 1, 2), (11, -3, 2)), ((-5, -1, 2), (11, -3, 2))]),
    (2, 157, 19, [(1, 1, 2), (-3, -1, 2), (0, 0, 1), (-420033, 33523, 2), (-106843163, 8527013, 2)],
     [((400569, -32067, 1058), (78700249, -6273331, 24334)), ((2015, -161, 2), (-79595, 6353, 2))]),
    (3, 157, 19, [(3, 1, 2), (1, 0, 1), (3, 1, 2), (30, 2, 1), (71, 5, 1)],
     [((44, -4, 1), (-699, 59, 2)), ((-2, 0, 1), (7, 1, 2))]),
    (4, 157, 19, [(3, 1, 2), (-1, 0, 1), (1, 0, 1), (3558, -279, 1), (3328500, -265635, 1)],
     [((-97, 7, 2), (-1248, 101, 1)), ((1950, -156, 1), (253529, -20231, 2))]),
    (5, 157, 19, [(1, 1, 2), (0, 0, 1), (3, 1, 2), (-194999, 15564, 1), (-45120022, 3600973, 1)],
     [((1451, -116, 1), (161185, -12863, 2)), ((7819, -629, 18), (486011, -38755, 54))]),
    (6, 257, 11, [(1, 0, 1), (0, 0, 1), (0, 0, 1), (-28295, -1765, 2), (1829595, 114127, 2)],
     [((48, 3, 1), (-32, -2, 1)), ((-171, -13, 2), (-449, -37, 2))]),
]

def el(K, t):
    a, b, den = t
    return (K(a) + K(b) * K.gen()) / den

def f2vec(bits):
    return vector(GF(2), [int(b) % 2 for b in bits])

def main(out_path):
    results = {}
    printed = list(read_table())
    assert len(TABLE) == len(printed) == 6
    for (i, d, r, acoef, pts), (j, disc, level, data) in zip(TABLE, printed):
        assert (i,d,r) == (j,disc,level)
        x = polygen(QQ, 'x')
        K = NumberField(x**2 - d, 'w'); w = K.gen()
        a = [el(K, t) for t in acoef]
        def convert(z):
            return QQ(z.a.numerator)/z.a.denominator + QQ(z.b.numerator)/z.b.denominator * w
        assert [a, *[[el(K,t) for t in pt] for pt in pts]] == [[convert(z) for z in row] for row in data]
        E = EllipticCurve(K, a)
        P = [E(el(K, u), el(K, v)) for (u, v) in pts]
        a1, a2, a3, a4, a6 = a
        b2, b4, b6, b8 = E.b_invariants()
        T = polygen(K, 'T')
        f = T**3 + b2 * T**2 + 8 * b4 * T + 16 * b6
        assert f.is_irreducible()
        assert all(c.is_integral() for c in f.list())
        bnfK = pari.bnfinit(K.pari_polynomial('y'), 1)
        assert int(pari.bnfcertify(bnfK)) == 1
        Lrel = K.extension(f, 't')
        Labs = Lrel.absolute_field('a')
        to_abs = Labs.structure()[1]     # Lrel -> Labs
        from_abs = Labs.structure()[0]   # Labs -> Lrel
        th = to_abs(Lrel.gen())
        wL = to_abs(Lrel(w))
        bnfL = pari.bnfinit(Labs.pari_polynomial('y'), 1)
        certL = int(pari.bnfcertify(bnfL))
        assert certL == 1
        hL = int(pari('(b)->b.no')(bnfL))
        assert hL % 2 == 1
        rec = {'d': d, 'r': r, 'hL': hL, 'L_sig': [int(s) for s in pari('(b)->b.sign')(bnfL)]}

        def pari_to(F, z):
            z = pari.lift(z)
            cs = [QQ(c) for c in pari.Vecrev(z)] if str(z.type()) == 't_POL' else [QQ(z)]
            g = F.gen()
            return sum(c * g**k for k, c in enumerate(cs))
        def L2pari(z):
            return pari(z.polynomial()).subst('x', 'y')  # polynomial in y mod defining polynomial
        def K2pari(z):
            return pari(z.polynomial()).subst('x', 'y')
        # S_K: primes above 2 and above the primes dividing the norm of disc(f)
        Nd = ZZ(f.discriminant().norm())
        rat = sorted(set([2] + [p for p, _ in Nd.factor()]))
        S_K = []
        for p in rat:
            for pr in pari.idealprimedec(bnfK, p):
                if p == 2 or int(pari.nfeltval(bnfK, K2pari(f.discriminant()), pr)) > 0:
                    S_K.append((p, pr))
        rec['S_K'] = [(p, int(pr[2]), int(pr[3])) for p, pr in S_K]
        assert all(int(pr[2]) == 1 for p, pr in S_K), "unramified primes expected in S"
        # primes of L above each v in S_K: those containing the image of v
        S_L_by_v = []
        for p, pr in S_K:
            pi_gen = pari_to(K, pari.nfbasistoalg(bnfK, pr[1]))  # second generator of pr
            idv = pari.idealadd(bnfL, p, L2pari(to_abs(Lrel(pi_gen))))
            above = [P for P in pari.idealprimedec(bnfL, p) if int(pari.idealval(bnfL, idv, P)) > 0]
            efsum = sum(int(P[2]) * int(P[3]) for P in above)
            assert efsum == 3 * int(pr[2]) * int(pr[3])
            S_L_by_v.append((p, pr, above))
        S_L = [P for _, _, ab in S_L_by_v for P in ab]
        # L(S,2) basis from bnfunits: S-units then fundamental units then torsion
        U = pari.bnfunits(bnfL, S_L)
        gens = U[0]
        ngen = len(gens)
        basis = []
        for j in range(ngen):
            g = gens[j]
            z = pari.nffactorback(bnfL, g) if str(g.type()) == 't_MAT' else g
            basis.append(pari_to(Labs, pari.nfbasistoalg(bnfL, z)))
        assert basis[-1] == Labs(-1), basis[-1]
        rec['dim_L_S_2'] = len(basis)

        def encode_L(z):
            # exponent vector mod 2 of z in L(S,2) on 'basis' (strip square ideals outside S first)
            zp = L2pari(z)
            fac = pari.idealfactor(bnfL, zp)
            J = pari.idealhnf(bnfL, 1)
            for k in range(int(pari.matsize(fac)[0])):
                Q, e = fac[k, 0], int(fac[k, 1])
                if any(pari.idealhnf(bnfL, Q) == pari.idealhnf(bnfL, S) for S in S_L):
                    continue
                assert e % 2 == 0, "odd valuation outside S"
                J = pari.idealmul(bnfL, J, pari.idealpow(bnfL, Q, e // 2))
            pr_ = pari.bnfisprincipal(bnfL, pari.idealpow(bnfL, J, hL), 1)
            assert all(int(c) == 0 for c in pr_[0])
            g = pari.nfbasistoalg(bnfL, pr_[1])
            zz = pari.nfbasistoalg(bnfL, zp)**hL / g**2
            ex = pari.bnfisunit(bnfL, zz, U)
            assert len(ex) == ngen, (len(ex), ngen)
            return f2vec([int(ex[j]) for j in range(ngen)])

        # self-check of the encoding
        for j, bz in enumerate(basis):
            v = encode_L(bz)
            assert list(v) == [1 if k == j else 0 for k in range(len(basis))], (j, v)

        # K(S,2) encoding for norms
        SKl = [pr for _, pr in S_K]
        UK = pari.bnfunits(bnfK, SKl)
        ngK = len(UK[0])
        def encode_K(z):
            zp = K2pari(z)
            fac = pari.idealfactor(bnfK, zp)
            J = pari.idealhnf(bnfK, 1)
            for k in range(int(pari.matsize(fac)[0])):
                Q, e = fac[k, 0], int(fac[k, 1])
                if any(pari.idealhnf(bnfK, Q) == pari.idealhnf(bnfK, S) for S in SKl):
                    continue
                assert e % 2 == 0
                J = pari.idealmul(bnfK, J, pari.idealpow(bnfK, Q, e // 2))
            hK = int(pari('(b)->b.no')(bnfK)); assert hK % 2 == 1
            pr_ = pari.bnfisprincipal(bnfK, pari.idealpow(bnfK, J, hK), 1)
            assert all(int(c) == 0 for c in pr_[0])
            g = pari.nfbasistoalg(bnfK, pr_[1])
            zz = pari.nfbasistoalg(bnfK, zp)**hK / g**2
            ex = pari.bnfisunit(bnfK, zz, UK)
            assert len(ex) == ngK
            return f2vec([int(ex[j]) for j in range(ngK)])
        Ncols = []
        for bz in basis:
            nz = from_abs(bz).relative_norm()
            assert nz.norm() == bz.norm()
            Ncols.append(encode_K(nz))
        # self-check of the K encoding on its own generators
        for j in range(ngK):
            gk = UK[0][j]
            zk = pari.nffactorback(bnfK, gk) if str(gk.type()) == 't_MAT' else gk
            vk = encode_K(pari_to(K, pari.nfbasistoalg(bnfK, zk)))
            assert list(vk) == [1 if k == j else 0 for k in range(ngK)], (j, vk)
        MN = Matrix(GF(2), Ncols).transpose()
        kerN = MN.right_kernel()
        rec['dim_norm_kernel'] = int(kerN.dimension())

        # ---- local coordinate maps at finite v ----
        def local_coords_maker(P, p):
            e = int(P[2])
            mod = pari.idealpow(bnfL, P, 2 * e + 1) if p == 2 else P
            bid = pari.idealstar(bnfL, mod, 2)
            cyc = [int(c) for c in pari('(b)->b.cyc')(bid)]
            ev = [k for k, c in enumerate(cyc) if c % 2 == 0]
            want = (2 + e * int(P[3])) if p == 2 else 2
            assert 1 + len(ev) == want
            # uniformiser: an element of valuation 1
            cand = [pari.nfbasistoalg(bnfL, P[1]), pari(p)]
            pi = None
            for c in cand:
                if int(pari.nfeltval(bnfL, c, P)) == 1:
                    pi = c; break
            k = 1
            while pi is None:
                c = cand[0] + p * k
                if int(pari.nfeltval(bnfL, c, P)) == 1:
                    pi = c
                k += 1
            def coords(zp):
                v = int(pari.nfeltval(bnfL, zp, P))
                u = zp * pi**(-v)
                lg = pari.ideallog(bnfL, u, bid)
                return [v % 2] + [int(lg[k]) % 2 for k in ev]
            return coords, want
        finite_maps = []
        for p, pr, above in S_L_by_v:
            cm = [local_coords_maker(P, p) for P in above]
            finite_maps.append((p, pr, above, cm))

        # expected local image dimension from the splitting of v in L (roots of f in K_v <-> primes with relative e f = 1)
        def n_roots(pr, above):
            return sum(1 for P in above if int(P[2]) * int(P[3]) == int(pr[2]) * int(pr[3]))
        # ---- real places ----
        RIF = RealIntervalField(400)
        embL = Labs.embeddings(RIF)
        embK = K.embeddings(RIF)
        real_places = []
        for sK in embK:
            above = [s for s in embL if (s(wL) - sK(w)).contains_zero()]
            real_places.append((sK, above))

        # ---- local squareness test for f(x) at a finite v of K (e = 1) ----
        modpr_cache = {}
        def is_local_square_K(z, p, pr):
            if z == 0:
                return False
            zp = K2pari(z)
            v = int(pari.nfeltval(bnfK, zp, pr))
            if v % 2:
                return False
            u = zp / pari(p)**v
            if p != 2:
                key = str(pr)
                if key not in modpr_cache:
                    modpr_cache[key] = pari.nfmodprinit(bnfK, pr)
                mp = modpr_cache[key]
                q = int(pr[0])**int(pr[3])
                res = pari.nfmodpr(bnfK, u, mp)
                return res**((q - 1) // 2) == res**0
            # p = 2, v unramified: u is a square iff u = s^2 mod 8 O_v
            tau = (1 + w) / 2
            for s0 in range(8):
                for s1 in range(8):
                    s = K(s0) + K(s1) * tau
                    if int(pari.nfeltval(bnfK, zp / pari(p)**v - K2pari(s * s), pr)) >= 3:
                        return True
            return False

        # ---- sample points ----
        tau = (1 + w) / 2
        def samples(p):
            out = []
            for kexp in (-6, -4, -2, 0, 1, 2, 3, 4):
                for a0 in range(-9, 10):
                    for b0 in range(-5, 6):
                        out.append((K(a0) + K(b0) * tau) * K(p)**kexp)
            return out
        local = {}
        cond_rows = []
        # finite places
        for (p, pr, above, cm) in finite_maps:
            want = n_roots(pr, above)
            dim2 = 0 if want == 0 else (1 if want == 1 else 2)
            dim_im = dim2 + (int(pr[3]) if p == 2 else 0)
            tot = sum(c[1] for c in cm)
            found = []
            for xs in samples(p):
                fx = f(xs)
                if not is_local_square_K(fx, p, pr):
                    continue
                al = L2pari(to_abs(Lrel(xs)) - th)
                vec = []
                for (coords, _) in cm:
                    vec += coords(al)
                found.append(vector(GF(2), vec))
                if Matrix(GF(2), found).rank() >= dim_im:
                    break
            rk = Matrix(GF(2), found).rank() if found else 0
            n_plain = len(found)
            if rk < dim_im and int(pr[3]) == 1:
                # near-root samples at a degree-one place
                m = (d - 1) // 4
                t0 = [t for t in range(p) if int(pari.nfeltval(bnfK, K2pari(tau - t), pr)) > 0]
                assert len(t0) == 1
                tr = [z for z in pari.polrootspadic(pari('x^2 - x - %d' % m), p, 60) if int(pari.lift(z) % p) == t0[0]]
                assert len(tr) == 1
                tZ = int(pari.lift(tr[0]))
                def to_Zp(c):
                    A = c[0] - c[1]; B = 2 * c[1]   # c = A + B tau
                    return A + B * tZ
                fv = [to_Zp(list(c)) for c in f.list()]  # coefficients as rationals in Z_p approximation
                M = p**60
                fv_int = [ (ZZ(cc.numerator()) * pow(ZZ(cc.denominator()), -1, M)) % M for cc in fv]
                polv = pari('Pol(%s)' % str(list(reversed([int(c) for c in fv_int]))))
                roots = pari.polrootspadic(polv, p, 50)
                for z in roots:
                    R = int(pari.lift(z))
                    for j in range(1, 15):
                        for c in range(-6, 7):
                            xs = K(R + c * p**j)
                            fx = f(xs)
                            if not is_local_square_K(fx, p, pr):
                                continue
                            al = L2pari(to_abs(Lrel(xs)) - th)
                            vec = []
                            for (coords, _) in cm:
                                vec += coords(al)
                            found.append(vector(GF(2), vec))
                        if Matrix(GF(2), found).rank() >= dim_im:
                            break
                rk = Matrix(GF(2), found).rank() if found else 0
            n_near = len(found) - n_plain
            if rk < dim_im and int(pr[3]) == 1:
                # exhaustive integers modulo p^5
                for xi in range(p**5):
                    xs = K(xi)
                    fx = f(xs)
                    if not is_local_square_K(fx, p, pr):
                        continue
                    al = L2pari(to_abs(Lrel(xs)) - th)
                    vec = []
                    for (coords, _) in cm:
                        vec += coords(al)
                    v_ = vector(GF(2), vec)
                    if v_ != 0 or len(found) == 0:
                        found.append(v_)
                        if Matrix(GF(2), found).rank() >= dim_im:
                            break
                rk = Matrix(GF(2), found).rank() if found else 0
            local[str((p, int(pr[3]), str(pr[1])))] = {'n_plain_samples': n_plain, 'n_near_root_samples': len(found) - n_plain if rk else 0, 'p': p, 'n_roots': want, 'dim_im_expected': dim_im, 'rank_found': rk, 'tot': tot, 'n_samples_used': len(found)}
            assert rk == dim_im, ("local image not reached", p, rk, dim_im)
            W = Matrix(GF(2), found).row_space()
            H = W.complement().basis_matrix() if False else Matrix(GF(2), W.basis()).right_kernel().basis_matrix()
            # residue columns of the norm-kernel basis
            resid = []
            for kv in kerN.basis():
                z = Labs(1)
                for bit, bz in zip(kv, basis):
                    if int(bit):
                        z *= bz
                zp = L2pari(z)
                vec = []
                for (coords, _) in cm:
                    vec += coords(zp)
                resid.append(vector(GF(2), vec))
            M = H * Matrix(GF(2), resid).transpose()
            cond_rows += [list(row) for row in M.rows()]
        # real places
        for (sK, above) in real_places:
            nreal = len(above)
            dim_im = 1 if nreal == 3 else 0
            found = []
            for a0 in range(-3000, 3001, 7):
                for den in (1, 3):
                    xs = K(a0) / den
                    fxv = sK(f(xs))
                    if fxv.contains_zero() or fxv < 0:
                        continue
                    vals = [s(to_abs(Lrel(xs)) - th) for s in above]
                    if any(vv.contains_zero() for vv in vals):
                        continue
                    found.append(vector(GF(2), [1 if vv < 0 else 0 for vv in vals]))
            for bb in range(-40, 41):
                for aa in range(-400, 401, 3):
                    xs = K(aa) + K(bb) * w
                    fxv = sK(f(xs))
                    if fxv.contains_zero() or fxv < 0:
                        continue
                    vals = [s(to_abs(Lrel(xs)) - th) for s in above]
                    if any(vv.contains_zero() for vv in vals):
                        continue
                    found.append(vector(GF(2), [1 if vv < 0 else 0 for vv in vals]))
                if found and Matrix(GF(2), found).rank() >= dim_im and len(found) > 50:
                    break
            rk = Matrix(GF(2), found).rank() if found else 0
            local['real_%s' % ('pos' if sK(w) > 0 else 'neg')] = {'n_real_roots': nreal, 'dim_im_expected': dim_im, 'rank_found': rk}
            assert rk == dim_im
            W = Matrix(GF(2), found).row_space()
            H = Matrix(GF(2), W.basis()).right_kernel().basis_matrix() if W.dimension() > 0 else Matrix.identity(GF(2), nreal)
            resid = []
            for kv in kerN.basis():
                z = Labs(1)
                for bit, bz in zip(kv, basis):
                    if int(bit):
                        z *= bz
                resid.append(vector(GF(2), [1 if s(z) < 0 else 0 for s in above]))
            M = H * Matrix(GF(2), resid).transpose()
            cond_rows += [list(row) for row in M.rows()]
        Sel = Matrix(GF(2), cond_rows).right_kernel() if cond_rows else VectorSpace(GF(2), kerN.dimension())
        rec['selmer_dim'] = int(Sel.dimension())
        rec['local'] = local
        # the points
        Bk = Matrix(GF(2), kerN.basis()).transpose()
        pv = []
        for Pt in P:
            X = 4 * Pt[0]
            v = encode_L(to_abs(Lrel(X)) - th)
            assert MN * v == 0
            c = Bk.solve_right(v)
            assert c in Sel
            pv.append(c)
        rec['points_independent_in_Sel'] = (Matrix(GF(2), pv).rank() == 2)
        rec['two_torsion_trivial'] = bool(f.is_irreducible())
        assert rec['selmer_dim'] == 2 and rec['two_torsion_trivial'] and rec['points_independent_in_Sel']
        results['E%d' % i] = rec
        print(ascii('E%d: h(L)=%d dim L(S,2)=%d normker=%d Sel2=%d pts_indep=%s' % (i, hL, rec['dim_L_S_2'], rec['dim_norm_kernel'], rec['selmer_dim'], rec['points_independent_in_Sel'])), flush=True)
    with open(out_path, 'x', encoding='ascii') as fo:
        json.dump(results, fo, indent=1, default=str)

if __name__ == '__main__':
    main(sys.argv[1])
