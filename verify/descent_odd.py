"""Odd class number variant of the descent for E6 in Table 5."""
from pathlib import Path
from sage.all import (
    EllipticCurve,
    GF,
    Matrix,
    NumberField,
    PolynomialRing,
    QQ,
    Qp,
    RealIntervalField,
    VectorSpace,
    pari,
    polygen,
    vector,
)

import json
from descent import (  # noqa: E402
    assert_all_factors_prime,
    bnf_member,
    isolate_real_roots_RIF,
    lift_qp_to_qq,
    local_image_matrix_at_place_real,
    nf_elem_from_pari,
    nf_pol_and_var,
    pari_elem_from_nf,
)

HASSE_FILE = Path(__file__).resolve().parent / "data" / "traces_257.json"


def build_local_mod2_map_odd(bnf_L, L, L_pol, L_var, P_pari, p, e_ram):
    """Exact F_2-coordinate extractor for L_P^* / (L_P^*)^2 without assuming h(L) = 1.

    Uses any algebraic integer pi_loc in O_L with exact valuation v_P(pi_loc) = 1
    (a local uniformizer at P). Modulus M = P^(2*e_ram + 1) for p == 2, else P.
    """
    candidates = [pari.nfbasistoalg(bnf_L, P_pari[1]), pari(p)]
    pi_alg = None
    for cand in candidates:
        if cand != 0 and int(pari.nfeltval(bnf_L, cand, P_pari)) == 1:
            pi_alg = cand
            break
    if pi_alg is None:
        # Try cand0 + p*k for small k
        c0 = candidates[0]
        for k in range(1, 20):
            cand = c0 + pari(p * k)
            if cand != 0 and int(pari.nfeltval(bnf_L, cand, P_pari)) == 1:
                pi_alg = cand
                break
    assert pi_alg is not None, f"Failed to find local uniformizer at p={p}, e={e_ram}"
    assert int(pari.nfeltval(bnf_L, pi_alg, P_pari)) == 1
    pi_L = nf_elem_from_pari(L, pi_alg)

    f_deg = int(P_pari[3])
    assert int(P_pari[2]) == e_ram
    deg_loc = e_ram * f_deg
    exp_mod = (2 * e_ram + 1) if p == 2 else 1
    expected_dim = (2 + deg_loc) if p == 2 else 2

    M_pari = pari.idealpow(bnf_L, P_pari, exp_mod)
    bid = pari.idealstar(bnf_L, M_pari, 2)
    cyc = [int(c) for c in pari("x->x.cyc")(bid)]
    even_idx = [i for i, c in enumerate(cyc) if c % 2 == 0]
    assert 1 + len(even_idx) == expected_dim, (
        f"Local mod2 dim mismatch at p={p}, e={e_ram}, f={f_deg}: "
        f"1 + {len(even_idx)} != {expected_dim}, cyc={cyc}"
    )

    def mod2_vec(alpha_L):
        assert alpha_L != 0
        a_pari = pari_elem_from_nf(L_pol, L_var, alpha_L)
        val = int(pari.nfeltval(bnf_L, a_pari, P_pari))
        u_pari = a_pari * (pi_alg ** (-val))
        assert int(pari.nfeltval(bnf_L, u_pari, P_pari)) == 0
        logv = pari.ideallog(bnf_L, u_pari, bid)
        assert len(logv) == len(cyc)
        return [val % 2] + [int(logv[i]) % 2 for i in even_idx]

    t1 = L(3) + L.gen()
    t2 = L(5) - 2 * L.gen() + L.gen() ** 2
    v1 = mod2_vec(t1)
    v2 = mod2_vec(t2)
    v12 = mod2_vec(t1 * t2)
    assert [(a + b) % 2 for a, b in zip(v1, v2)] == v12, "mod2_vec not multiplicative"
    assert all(x == 0 for x in mod2_vec(t1 ** 2)), "mod2_vec nonzero on square"

    return pi_L, pi_alg, M_pari, bid, even_idx, expected_dim, mod2_vec


def build_unit_mod2_map_odd(bnf, F, F_pol, F_var, S_primes):
    """Exact F_2-basis of F(S, 2) for a certified number field F with ODD class number h."""
    h = int(bnf_member(bnf, "no"))
    assert h % 2 == 1, f"Expected odd class number, got h={h}"
    tu = bnf_member(bnf, "tu")
    tors_order = int(tu[0])
    assert tors_order == 2, f"Expected roots of unity == +-1, got order {tors_order}"
    fu = bnf_member(bnf, "fu")
    r1, r2 = [int(s) for s in bnf_member(bnf, "sign")]
    n_fu = r1 + r2 - 1
    assert len(fu) == n_fu

    basis_elems = [F(-1)]
    basis_info = ["-1"]
    for j in range(n_fu):
        u_alg = pari.nfbasistoalg(bnf, fu[j])
        u_F = nf_elem_from_pari(F, u_alg)
        assert abs(int(u_F.norm())) == 1 and u_F.is_integral()
        basis_elems.append(u_F)
        basis_info.append(f"fu_{j}")

    pi_algs = []
    for idx, P_pari in enumerate(S_primes):
        Ph = pari.idealpow(bnf, P_pari, h)
        princ = pari.bnfisprincipal(bnf, Ph, 1)
        assert list(princ[0]) == [] or all(int(c) == 0 for c in princ[0]), f"P^h not principal: {princ[0]}"
        pi_alg = pari.nfbasistoalg(bnf, princ[1])
        assert pari.idealhnf(bnf, pi_alg) == Ph
        pi_F = nf_elem_from_pari(F, pi_alg)
        basis_elems.append(pi_F)
        basis_info.append(f"pi_{idx}(p={int(P_pari[0])},e={int(P_pari[2])},f={int(P_pari[3])},val={h})")
        pi_algs.append(pi_alg)

    def encode(alpha_F, allow_squares=False):
        a_pari = pari_elem_from_nf(F_pol, F_var, alpha_F)
        exps_P = []
        u_pari = a_pari
        for P_pari, pi_alg in zip(S_primes, pi_algs):
            v = int(pari.nfeltval(bnf, u_pari, P_pari))
            exps_P.append(v)
            if v % 2 == 1:
                u_pari = u_pari * (pi_alg ** (-1))
                # Now valuation at P_pari is v - h, which is EVEN since h is odd.
            assert int(pari.nfeltval(bnf, u_pari, P_pari)) % 2 == 0
        # Strip ALL square ideal factors (both at S and, if allow_squares, outside S).
        id_u = pari.idealhnf(bnf, u_pari)
        fac = pari.idealfactor(bnf, id_u)
        n_rows = int(pari.matsize(fac)[0])
        if n_rows > 0:
            J_pari = pari.idealhnf(bnf, 1)
            for i in range(n_rows):
                Q_pari = fac[i, 0]
                e_q = int(fac[i, 1])
                if not allow_squares:
                    in_S = any(pari.idealhnf(bnf, Q_pari) == pari.idealhnf(bnf, P_S) for P_S in S_primes)
                    assert in_S, f"Unexpected factor outside S at {Q_pari} for {alpha_F}"
                assert e_q % 2 == 0, f"Odd valuation {e_q} at {Q_pari} for {alpha_F}"
                J_pari = pari.idealmul(bnf, J_pari, pari.idealpow(bnf, Q_pari, e_q // 2))
            # J^2 = (u_pari) is principal and h is odd, so J MUST be principal!
            princ = pari.bnfisprincipal(bnf, J_pari, 1)
            assert list(princ[0]) == [] or all(int(c) == 0 for c in princ[0]), f"J not principal: {princ[0]}"
            g_alg = pari.nfbasistoalg(bnf, princ[1])
            assert pari.idealhnf(bnf, g_alg) == J_pari
            u_pari = u_pari * (g_alg ** (-2))
        u_F = nf_elem_from_pari(F, u_pari)
        assert abs(u_F.norm()) == 1 and u_F.is_integral(), f"Not a unit: {u_F}, norm={u_F.norm()}"
        u_exps = pari.bnfisunit(bnf, u_pari)
        assert len(u_exps) == n_fu + 1, f"Unexpected bnfisunit length: {u_exps}"
        e_fu = [int(u_exps[j]) for j in range(n_fu)]
        e_tors = int(u_exps[n_fu])
        recon = F(-1) ** e_tors
        for j in range(n_fu):
            recon *= basis_elems[1 + j] ** e_fu[j]
        assert recon == u_F, f"Unit decomposition check failed: {recon} != {u_F}"
        return [e_tors % 2] + [e % 2 for e in e_fu] + [e % 2 for e in exps_P]

    for i, b in enumerate(basis_elems):
        v = encode(b)
        exp = [int(i == j) for j in range(len(basis_elems))]
        assert v == exp, f"Basis encode mismatch at {i}: {v} != {exp}"

    # Verify homomorphism property on random products and squares
    t1 = basis_elems[0] * basis_elems[1] * basis_elems[-1]
    t2 = basis_elems[2] * basis_elems[-2]
    v1 = encode(t1)
    v2 = encode(t2)
    v12 = encode(t1 * t2)
    assert [(a + b) % 2 for a, b in zip(v1, v2)] == v12
    assert all(x == 0 for x in encode(t1 ** 2))

    return basis_elems, basis_info, encode


def compute_local_kummer_conditions_odd(
    K, bnf_K, f, w_in_K, L_abs, bnf_L, L_pol, L_var, K_to_L, theta_in_L, p_K_pari, p_int, b_elems_N, P_list_above
):
    """Compute local Kummer conditions with the odd class number variant."""
    local_maps = []
    tot_dim = 0
    for P_pari in P_list_above:
        e_ram = int(P_pari[2])
        f_deg = int(P_pari[3])
        pi_L, pi_alg, M_pari, bid, even_idx, exp_dim, mod2_vec = build_local_mod2_map_odd(
            bnf_L, L_abs, L_pol, L_var, P_pari, p_int, e_ram
        )
        local_maps.append({
            "P_pari": P_pari,
            "e_ram": e_ram,
            "f_deg": f_deg,
            "pi_L": pi_L,
            "exp_dim": exp_dim,
            "mod2_vec": mod2_vec,
        })
        tot_dim += exp_dim

    V_A = VectorSpace(GF(2), tot_dim)
    res_cols = []
    for elem in b_elems_N:
        vec = []
        for lm in local_maps:
            vec.extend(lm["mod2_vec"](elem))
        res_cols.append(V_A(vec))

    prec = 160
    Qp_field = Qp(p_int, prec=prec, type="capped-rel")
    R_Qp = PolynomialRing(Qp_field, "t")
    f_K_poly = R_Qp(K.defining_polynomial().list())
    k_roots = f_K_poly.roots(multiplicities=False)
    if len(k_roots) == 0:
        d_int = int(-(K.defining_polynomial()[0]))
        assert d_int % 4 == 1
        tau_poly = R_Qp([QQ((1 - d_int) // 4), QQ(-1), QQ(1)])
        Kv = Qp_field.extension(tau_poly, names="tauv")
        tau_kv = Kv.gen()
        w_kv = 2 * tau_kv - 1
        assert w_kv ** 2 == Kv(d_int)
        deg_Kv = 2
        is_inert = True
    else:
        assert len(k_roots) == 2
        gen_K = nf_elem_from_pari(K, pari.nfbasistoalg(bnf_K, p_K_pari[1]))
        chosen = None
        for r_k in k_roots:
            val_g = sum(QQ(c) * (r_k ** i) for i, c in enumerate(gen_K.list()))
            if val_g.valuation() > 0:
                chosen = r_k
                break
        assert chosen is not None
        Kv = Qp_field
        w_kv = chosen
        deg_Kv = 1
        is_inert = False

    def K_to_Kv(a):
        return sum(Kv(QQ(c)) * (w_kv ** i) for i, c in enumerate(a.list()))

    R_Kv = PolynomialRing(Kv, "T")
    f_Kv_poly = R_Kv([K_to_Kv(c) for c in f.list()])
    f_roots_Kv = f_Kv_poly.roots(multiplicities=False)
    assert len(f_roots_Kv) in (0, 1, 3)
    dim_2tors = 0 if len(f_roots_Kv) == 0 else (1 if len(f_roots_Kv) == 1 else 2)
    dim_im = dim_2tors + (deg_Kv if p_int == 2 else 0)

    def approx_Kv_to_K(x_kv):
        if x_kv == 0:
            return K(0)
        if is_inert:
            v = int(x_kv.valuation())
            scale = QQ(p_int) ** v if v < 0 else QQ(1)
            u_kv = x_kv * (Kv(p_int) ** (-v)) if v < 0 else x_kv
            cs = list(u_kv.polynomial().list())
            while len(cs) < 2:
                cs.append(0)
            q_cs = [
                lift_qp_to_qq(c, Qp_field, p_int) if hasattr(c, "precision_absolute") else QQ(c)
                for c in cs
            ]
            q0 = q_cs[0] * scale
            q1 = q_cs[1] * scale
            res_K = K(q0 + q1 / 2) + K(q1 / 2) * w_in_K
            diff = K_to_Kv(res_K) - x_kv
            assert diff == 0 or int(diff.valuation()) >= prec + min(0, v) - 5
            return res_K
        res_K = K(lift_qp_to_qq(x_kv, Qp_field, p_int))
        diff = K_to_Kv(res_K) - x_kv
        assert diff == 0 or int(diff.valuation()) >= prec + min(0, int(x_kv.valuation())) - 5
        return res_K

    def phi_v_point(x_kv):
        x_K = approx_Kv_to_K(x_kv)
        v_x = int(x_kv.valuation()) if x_kv != 0 else 0
        eff_prec = prec + min(0, v_x) - 20
        alpha = K_to_L(x_K) - theta_in_L
        a_pari = pari_elem_from_nf(L_pol, L_var, alpha)
        vec = []
        for lm in local_maps:
            vP = int(pari.nfeltval(bnf_L, a_pari, lm["P_pari"]))
            assert lm["e_ram"] * eff_prec > 2 * lm["e_ram"] + vP
            vec.extend(lm["mod2_vec"](alpha))
        return V_A(vec)

    found_vecs = []
    f_der_Kv = f_Kv_poly.derivative()
    for r_kv in f_roots_Kv:
        r_K = approx_Kv_to_K(r_kv)
        alpha_r = K_to_L(r_K) - theta_in_L
        a_pari = pari_elem_from_nf(L_pol, L_var, alpha_r)
        vals = [int(pari.nfeltval(bnf_L, a_pari, lm["P_pari"])) for lm in local_maps]
        hit = [i for i, v in enumerate(vals) if v > 80]
        assert len(hit) == 1
        h_idx = hit[0]
        fp_r = f_der_Kv(r_kv)
        assert fp_r != 0 and int(fp_r.valuation()) < 40
        vec = []
        for i, lm in enumerate(local_maps):
            if i == h_idx:
                vec.extend(lm["mod2_vec"](K_to_L(approx_Kv_to_K(fp_r))))
            else:
                assert lm["e_ram"] * (prec - 20) > 2 * lm["e_ram"] + vals[i]
                vec.extend(lm["mod2_vec"](alpha_r))
        found_vecs.append(V_A(vec))

    def current_rank():
        return Matrix(GF(2), found_vecs).rank() if found_vecs else 0

    def try_x(x_kv):
        fx = f_Kv_poly(x_kv)
        if fx == 0:
            return
        if fx.is_square():
            v_obj = phi_v_point(x_kv)
            if v_obj not in V_A.subspace(found_vecs):
                found_vecs.append(v_obj)

    gen_O = tau_kv if is_inert else w_kv
    for mode in ("sq_inf", "lin_inf", "affine"):
        if current_rank() >= dim_im:
            break
        if mode in ("sq_inf", "lin_inf"):
            for k_pow in range(1, 12):
                if current_rank() >= dim_im:
                    break
                pk = Kv(p_int) ** (-2 * k_pow)
                if is_inert:
                    for a in range(1, 12):
                        for b in range(0, 8):
                            if a % p_int == 0 and b % p_int == 0:
                                continue
                            val = Kv(a) + Kv(b) * gen_O
                            try_x(pk * (val ** 2 if mode == "sq_inf" else val))
                            if current_rank() >= dim_im:
                                break
                        if current_rank() >= dim_im:
                            break
                else:
                    for a in range(1, 32):
                        if a % p_int == 0:
                            continue
                        val = Kv(a)
                        try_x(pk * (val ** 2 if mode == "sq_inf" else val))
                        if current_rank() >= dim_im:
                            break
        else:
            if is_inert:
                for a in range(-24, 25):
                    for b in range(-12, 13):
                        try_x(Kv(a) + Kv(b) * gen_O)
                        if current_rank() >= dim_im:
                            break
                    if current_rank() >= dim_im:
                        break
            else:
                for a in range(-200, 201):
                    try_x(Kv(a))
                    if current_rank() >= dim_im:
                        break
                for r_kv in f_roots_Kv:
                    for k_pow in range(0, 10):
                        pk = Kv(p_int) ** k_pow
                        for a in range(-20, 21):
                            if a == 0:
                                continue
                            try_x(r_kv + pk * Kv(a))
                            if current_rank() >= dim_im:
                                break
                        if current_rank() >= dim_im:
                            break

    rk = current_rank()
    assert rk == dim_im, f"Failed to span im(phi_v) at p={p_int}: {rk} != {dim_im}"
    M_im = Matrix(GF(2), found_vecs)
    H = M_im.right_kernel().basis_matrix()
    assert H.nrows() == tot_dim - dim_im and H.rank() == tot_dim - dim_im
    assert all(H * w == 0 for w in found_vecs)
    M_res = Matrix(GF(2), res_cols).transpose()
    cond_mat = H * M_res
    cond_rows = [[int(x) for x in row] for row in cond_mat.rows()]
    return cond_rows, {
        "p_int": int(p_int),
        "is_inert": is_inert,
        "deg_Kv": deg_Kv,
        "n_primes_above": len(local_maps),
        "primes_ef": [(lm["e_ram"], lm["f_deg"], lm["exp_dim"]) for lm in local_maps],
        "tot_dim_Av_mod2": tot_dim,
        "dim_E_Kv_2tors": dim_2tors,
        "dim_im_phi_v": dim_im,
        "n_cond_rows": len(cond_rows),
    }


def check_e6(K257,ainvs,Q1_xy,Q2_xy):
    w = K257.gen()
    bnf_K = pari.bnfinit(K257.pari_polynomial(), 1)
    clK_grh = str(bnf_member(bnf_K, "clgp"))
    cert_K = int(pari.bnfcertify(bnf_K))
    assert cert_K == 1
    clK_cert = str(bnf_member(bnf_K, "clgp"))
    assert clK_grh == clK_cert
    K_pol, K_var = nf_pol_and_var(bnf_K)
    assert int(bnf_member(bnf_K, "no")) == 3

    E6 = EllipticCurve(K257, ainvs)
    Q1 = E6(Q1_xy)
    Q2 = E6(Q2_xy)

    # Check conductor, discriminant, local data at 11, and all 15 primes vs traces_257.json
    cond = E6.conductor()
    assert int(cond.norm()) == 121
    assert cond == K257.ideal(11)
    disc_norm = int(E6.discriminant().norm())
    assert disc_norm == -161051
    disc_fac = assert_all_factors_prime(disc_norm)
    assert disc_fac == [[11, 5]]
    P11_list = [P for P, _ in K257.ideal(11).factor()]
    local_11 = []
    for P11 in P11_list:
        ld = E6.local_data(P11)
        kod = str(ld.kodaira_symbol())
        split_mult = bool(ld.has_split_multiplicative_reduction())
        nonsplit_mult = bool(ld.has_nonsplit_multiplicative_reduction())
        assert nonsplit_mult and not split_mult
        local_11.append({
            "prime": str(P11.gens_two()[1]),
            "kodaira": kod,
            "v_disc": int(ld.discriminant_valuation()),
            "v_cond": int(ld.conductor_valuation()),
            "tamagawa": int(ld.tamagawa_number()),
            "a_P": -1,
        })

    hasse_doc = json.loads(HASSE_FILE.read_text(encoding="utf-8"))
    trace_checks = []
    for rec in hasse_doc["primes_checked"]:
        p = int(rec["p"])
        want = int(rec["lambda_p"])
        if rec["split"]:
            Ps = [P for P, _ in K257.ideal(p).factor()]
            assert len(Ps) == 2
            a1 = int(E6.reduction(Ps[0]).trace_of_frobenius())
            a2 = int(E6.reduction(Ps[1]).trace_of_frobenius())
            assert a1 * a2 == want, f"Mismatch at split p={p}: {a1}*{a2} != {want}"
            trace_checks.append({"p": p, "split": True, "a_q": [a1, a2], "lambda_p": a1 * a2, "mod5": [a1 % 5, a2 % 5]})
        else:
            P = K257.ideal(p)
            a = int(E6.reduction(P).trace_of_frobenius())
            assert a == want, f"Mismatch at inert p={p}: {a} != {want}"
            trace_checks.append({"p": p, "split": False, "lambda_p": a})

    tors_order = int(E6.torsion_order())
    assert tors_order == 1

    # Also verify torsion=1 by elementary inert-prime group orders (p=3,5,7 -> 15,25,52)
    ord_3 = int(E6.reduction(K257.ideal(3)).cardinality())
    ord_5 = int(E6.reduction(K257.ideal(5)).cardinality())
    ord_7 = int(E6.reduction(K257.ideal(7)).cardinality())
    assert (ord_3, ord_5, ord_7) == (15, 25, 52)

    # 2-descent cubic model Y^2 = f(X)
    a1, a2, a3, a4, a6 = ainvs
    b2, b4, b6, b8 = E6.b_invariants()
    T = polygen(K257)
    f = T**3 + b2 * T**2 + 8 * b4 * T + 16 * b6
    assert all(c.is_integral() for c in f.list())
    assert f.is_irreducible()
    disc_f = f.discriminant()
    for pt in (Q1, Q2):
        X_pt = 4 * pt[0]
        Y_pt = 4 * (2 * pt[1] + a1 * pt[0] + a3)
        assert Y_pt ** 2 == f(X_pt)

    L_rel = K257.extension(f, "th")
    L_abs = L_rel.absolute_field("a")
    poly_abs = pari.polredbest(L_abs.pari_polynomial())
    R_QQ = PolynomialRing(QQ, "x")
    p_best_QQ = R_QQ([c.sage() for c in pari.Vecrev(poly_abs)])
    L_best = NumberField(p_best_QQ, "x")

    R_Lb = PolynomialRing(L_best, "u")
    K_roots = R_Lb(K257.defining_polynomial().list()).roots(multiplicities=False)
    K_to_L = None
    theta_in_L = None
    for wr in K_roots:
        f_in_Lb = R_Lb([sum(QQ(c) * (wr ** i) for i, c in enumerate(coeff.list())) for coeff in f.list()])
        for cand in f_in_Lb.roots(multiplicities=False):
            M_gen = Matrix(QQ, [list((wr ** i) * (cand ** j)) for i in range(2) for j in range(3)])
            if M_gen.rank() == 6:
                K_to_L = K257.hom([wr], L_best)
                theta_in_L = cand
                break
        if K_to_L is not None:
            break
    assert K_to_L is not None and theta_in_L is not None
    assert sum(K_to_L(c) * (theta_in_L ** i) for i, c in enumerate(f.list())) == 0

    bnf_L = pari.bnfinit(poly_abs, 1)
    clL_grh = str(bnf_member(bnf_L, "clgp"))
    cert_L = int(pari.bnfcertify(bnf_L))
    assert cert_L == 1
    clL_cert = str(bnf_member(bnf_L, "clgp"))
    assert clL_grh == clL_cert
    L_pol, L_var = nf_pol_and_var(bnf_L)
    disc_L = int(pari.nfdisc(poly_abs))
    disc_L_fac = assert_all_factors_prime(disc_L)

    # S_K and S_L
    disc_f_norm = int(disc_f.norm())
    fac_2df = assert_all_factors_prime(2 * disc_f_norm)
    rat_primes = sorted(p for p, _ in fac_2df)
    S_K = []
    disc_f_pari = pari_elem_from_nf(K_pol, K_var, disc_f)
    for p in rat_primes:
        for P_K in pari.idealprimedec(bnf_K, p):
            if p == 2 or int(pari.nfeltval(bnf_K, disc_f_pari, P_K)) > 0:
                S_K.append((p, P_K))

    S_L = []
    S_L_by_pK = []
    for p, P_K in S_K:
        gen_PK_K = nf_elem_from_pari(K257, pari.nfbasistoalg(bnf_K, P_K[1]))
        gen_PK_L = K_to_L(gen_PK_K)
        id_PK_L = pari.idealadd(
            bnf_L,
            pari.idealhnf(bnf_L, p),
            pari.idealhnf(bnf_L, pari_elem_from_nf(L_pol, L_var, gen_PK_L)),
        )
        above = [P_L for P_L in pari.idealprimedec(bnf_L, p) if int(pari.idealval(bnf_L, id_PK_L, P_L)) > 0]
        assert sum(int(P_L[2]) * int(P_L[3]) for P_L in above) == 3 * int(P_K[2]) * int(P_K[3])
        S_L_by_pK.append((p, P_K, above))
        S_L.extend(above)

    L_basis, L_binfo, L_encode = build_unit_mod2_map_odd(bnf_L, L_best, L_pol, L_var, S_L)
    K_basis, K_binfo, K_encode = build_unit_mod2_map_odd(bnf_K, K257, K_pol, K_var, [P_K for _, P_K in S_K])

    # Norm map N_{L/K}: L(S_L, 2) -> K(S_K, 2)
    M_Kth = Matrix(QQ, [list((K_to_L(w) ** i) * (theta_in_L ** j)) for i in range(2) for j in range(3)])
    M_Kth_inv = M_Kth.inverse()

    def rel_norm_L_to_K(alpha_L):
        mat = []
        for k in range(3):
            prod = alpha_L * (theta_in_L ** k)
            coords_Q = vector(QQ, list(prod)) * M_Kth_inv
            mat.append([coords_Q[j] + coords_Q[3 + j] * w for j in range(3)])
        return Matrix(K257, mat).transpose().determinant()

    norm_cols = []
    for b in L_basis:
        nb = rel_norm_L_to_K(b)
        assert nb.norm() == b.norm()
        norm_cols.append(K_encode(nb))
    ker_N = Matrix(GF(2), norm_cols).transpose().right_kernel()
    b_vecs_N = ker_N.basis()
    b_elems_N = []
    for kv in b_vecs_N:
        prod = L_best(1)
        for bit, elem in zip(kv, L_basis):
            if int(bit) == 1:
                prod *= elem
        b_elems_N.append(prod)

    r_roots, R_QQ = isolate_real_roots_RIF(L_best, poly_abs)
    real_rows, real_info = local_image_matrix_at_place_real(w, K_to_L, theta_in_L, r_roots, R_QQ, b_elems_N)

    all_cond_rows = list(real_rows)
    local_infos = []
    for p, P_K, above in S_L_by_pK:
        rows_p, info_p = compute_local_kummer_conditions_odd(
            K257, bnf_K, f, w, L_best, bnf_L, L_pol, L_var, K_to_L, theta_in_L, P_K, p, b_elems_N, above
        )
        all_cond_rows.extend(rows_p)
        local_infos.append(info_p)

    Sel_space = Matrix(GF(2), all_cond_rows).right_kernel()
    sel2_rank = int(Sel_space.dimension())
    assert sel2_rank == 2, f"Expected Sel^2 rank 2, got {sel2_rank}"

    # Verify Q1, Q2 map to F_2-independent elements of Sel^2!
    def pt_to_L_vec(pt):
        return vector(GF(2), L_encode(K_to_L(4 * pt[0]) - theta_in_L, allow_squares=True))

    vQ1 = pt_to_L_vec(Q1)
    vQ2 = pt_to_L_vec(Q2)
    M_N_basis = Matrix(GF(2), b_vecs_N)
    cQ1 = M_N_basis.solve_left(vQ1)
    cQ2 = M_N_basis.solve_left(vQ2)
    assert cQ1 in Sel_space and cQ2 in Sel_space
    assert Matrix(GF(2), [cQ1, cQ2]).rank() == 2

    # Height pairing determinant cross-check
    hdet = float(E6.height_pairing_matrix([Q1, Q2]).determinant())
    assert hdet > 0

    out = {
        "K_257_cert": {
            "disc": int(K257.discriminant()),
            "disc_factored_prime_verified": assert_all_factors_prime(K257.discriminant()),
            "clgp_GRH": clK_grh,
            "clgp_cert": clK_cert,
            "reg": str(bnf_member(bnf_K, "reg")),
            "bnfcertify": cert_K,
        },
        "E6": {
            "ainvs": [str(a) for a in ainvs],
            "j_invariant": str(E6.j_invariant()),
            "cond_norm": 121,
            "disc_norm": str(disc_norm),
            "disc_factored_prime_verified": disc_fac,
            "local_11": local_11,
            "trace_checks_15_primes": trace_checks,
            "inert_group_orders_3_5_7": [ord_3, ord_5, ord_7],
            "torsion_order": tors_order,
            "Q1": [str(c) for c in Q1_xy],
            "Q2": [str(c) for c in Q2_xy],
            "height_pairing_det_sage": round(hdet, 6),
            "L_field": {
                "poly_abs": str(poly_abs),
                "degree": int(L_best.degree()),
                "disc": str(disc_L),
                "disc_factored_prime_verified": disc_L_fac,
                "signature": [int(s) for s in bnf_member(bnf_L, "sign")],
                "reg": str(bnf_member(bnf_L, "reg")),
                "fu_count": len(bnf_member(bnf_L, "fu")),
                "tu_order": int(bnf_member(bnf_L, "tu")[0]),
                "clgp_GRH": clL_grh,
                "clgp_cert": clL_cert,
                "bnfcertify": cert_L,
            },
            "two_disc_f_norm_factored_prime_verified": fac_2df,
            "f_coeffs": [str(c) for c in f.list()],
            "dim_L_SL_2": len(L_basis),
            "dim_K_SK_2": len(K_basis),
            "dim_L_SL_2_N": len(b_elems_N),
            "real_conditions": real_info,
            "finite_conditions": local_infos,
            "selmer_2_rank": sel2_rank,
            "Q1_Q2_in_Sel2_and_indep": True,
            "unconditional_rank": 2,
            "sha_2_rank": 0,
            "status": "UNCONDITIONAL",
        },
    }
    return out["E6"]
