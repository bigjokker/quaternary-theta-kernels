"""Explicit 2-descent by x minus T for E1 through E5 in Table 5."""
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
    ZZ,
    kronecker,
    pari,
    polygen,
    vector,
)
def bnf_member(bnf, name):
    return pari(f"x->x.{name}")(bnf)


def nf_pol_and_var(bnf):
    nf_pol = pari("x->x.pol")(bnf)
    var_name = str(pari.variable(nf_pol))
    return nf_pol, var_name


def pari_elem_from_nf(nf_pol, var_name, elem):
    coeffs = [pari(QQ(c)) for c in elem.list()]
    return pari.Mod(pari.Polrev(coeffs, var_name), nf_pol)


def nf_elem_from_pari(F, alg):
    pol = pari.lift(alg)
    coeffs = [QQ(c.sage()) for c in pari.Vecrev(pol)]
    d = F.degree()
    assert len(coeffs) <= d, f"Too many coeffs {len(coeffs)} for degree {d}: {coeffs}"
    if len(coeffs) < d:
        coeffs.extend([QQ(0)] * (d - len(coeffs)))
    return F(coeffs)


def lift_qp_to_qq(c, Qp_field, p_int):
    if c == 0:
        return QQ(0)
    v = int(c.valuation())
    if v < 0:
        u = c * (Qp_field(p_int) ** (-v))
        return QQ(u.lift()) * (QQ(p_int) ** v)
    return QQ(c.lift())


def assert_all_factors_prime(n_val):
    fac = pari.factor(abs(int(n_val)))
    n_rows = int(pari.matsize(fac)[0])
    out = []
    for i in range(n_rows):
        pr = int(fac[i, 0])
        ex = int(fac[i, 1])
        assert int(pari.isprime(pr)) == 1, f"Non-prime factor {pr} in {n_val}"
        out.append([pr, ex])
    return out


def build_local_mod2_map(bnf_L, L, L_pol, L_var, P_pari, p, e_ram):
    """Build exact F_2-coordinate extractor for L_P^* / (L_P^*)^2.

    Uses:
    - Fixed uniformizer pi_P generating the principal ideal P (verified since h(L) = 1).
    - Modulus M = P^(2*e_ram + 1) if p == 2 else P.
    - By Hensel's lemma, 1 + P^(2*e_ram + 1) subset (O_{L_P}^*)^2 for p == 2
      (and 1 + P subset (O_{L_P}^*)^2 for odd p).
    - PARI idealprimedec layout: [p, a, e, f, b] (0-indexed: e=P[2], f=P[3]).
    """
    princ = pari.bnfisprincipal(bnf_L, P_pari, 1)
    assert list(princ[0]) == [] or all(int(c) == 0 for c in princ[0]), f"P not principal: {princ[0]}"
    pi_alg = pari.nfbasistoalg(bnf_L, princ[1])
    pi_L = nf_elem_from_pari(L, pi_alg)
    assert pari.idealhnf(bnf_L, pi_alg) == pari.idealhnf(bnf_L, P_pari)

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

    # Quick homomorphism sanity checks
    t1 = L(3) + L.gen()
    t2 = L(5) - 2 * L.gen() + L.gen() ** 2
    v1 = mod2_vec(t1)
    v2 = mod2_vec(t2)
    v12 = mod2_vec(t1 * t2)
    assert [(a + b) % 2 for a, b in zip(v1, v2)] == v12, "mod2_vec not multiplicative"
    assert all(x == 0 for x in mod2_vec(t1 ** 2)), "mod2_vec nonzero on square"

    return pi_L, pi_alg, M_pari, bid, even_idx, expected_dim, mod2_vec


def build_unit_mod2_map(bnf, F, F_pol, F_var, S_primes):
    """For a certified number field F with h(F) = 1, build exact F_2-basis of F(S, 2)."""
    assert int(bnf_member(bnf, "no")) == 1, "Expected class number 1"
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
        princ = pari.bnfisprincipal(bnf, P_pari, 1)
        assert all(int(c) == 0 for c in princ[0])
        pi_alg = pari.nfbasistoalg(bnf, princ[1])
        assert pari.idealhnf(bnf, pi_alg) == pari.idealhnf(bnf, P_pari)
        pi_F = nf_elem_from_pari(F, pi_alg)
        basis_elems.append(pi_F)
        basis_info.append(f"pi_{idx}(p={int(P_pari[0])},e={int(P_pari[2])},f={int(P_pari[3])})")
        pi_algs.append(pi_alg)

    def encode(alpha_F, allow_squares=False):
        """Return F_2 vector in basis [-1, fu_0, ..., fu_{n_fu-1}, pi_0, ...] for alpha_F in F(S, 2).
        When allow_squares=True, strips any square ideal factor J^2 supported outside S (using h(F)=1).
        """
        a_pari = pari_elem_from_nf(F_pol, F_var, alpha_F)
        exps_P = []
        u_pari = a_pari
        for P_pari, pi_alg in zip(S_primes, pi_algs):
            v = int(pari.nfeltval(bnf, u_pari, P_pari))
            exps_P.append(v)
            if v != 0:
                u_pari = u_pari * (pi_alg ** (-v))
        if allow_squares:
            id_u = pari.idealhnf(bnf, u_pari)
            fac = pari.idealfactor(bnf, id_u)
            n_rows = int(pari.matsize(fac)[0])
            if n_rows > 0:
                J_pari = pari.idealhnf(bnf, 1)
                for i in range(n_rows):
                    Q_pari = fac[i, 0]
                    e_q = int(fac[i, 1])
                    assert e_q % 2 == 0, f"Odd valuation {e_q} outside S at prime {Q_pari} for {alpha_F}"
                    J_pari = pari.idealmul(bnf, J_pari, pari.idealpow(bnf, Q_pari, e_q // 2))
                princ = pari.bnfisprincipal(bnf, J_pari, 1)
                assert list(princ[0]) == [] or all(int(c) == 0 for c in princ[0])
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

    return basis_elems, basis_info, encode


def isolate_real_roots_RIF(L, poly_abs):
    """Return certified RIF isolating intervals for all real embeddings of L."""
    RIF_hi = RealIntervalField(300)
    R_QQ = PolynomialRing(QQ, "x")
    p_QQ = R_QQ([c.sage() for c in pari.Vecrev(poly_abs)])
    r_roots = p_QQ.roots(RIF_hi, multiplicities=False)
    sig = L.signature()
    assert len(r_roots) == sig[0], f"Expected {sig[0]} real roots, got {len(r_roots)}"
    return r_roots, R_QQ


def local_image_matrix_at_place_real(w_in_K, K_to_L, theta_in_L, r_roots, R_QQ, b_elems_N):
    """Exact real local conditions for delta in L(S_L, 2)_N.

    At each real embedding sigma: K -> R, norm = +1 forces sgn(delta(r_1)) = +1 when f^sigma
    has 1 real root, and when f^sigma has 3 real roots r_1 < r_2 < r_3, the image of E(R)
    in the norm-1 subgroup of (R^*/R^{*2})^3 is {(+,+,+), (+,-,-)}, so sgn(delta(r_1)) = +1
    is both necessary and sufficient.
    """
    w_poly = R_QQ(K_to_L(w_in_K).list())
    th_poly = R_QQ(theta_in_L.list())
    groups = {"pos": [], "neg": []}
    for r_iv in r_roots:
        w_iv = w_poly(r_iv)
        assert not (0 in w_iv)
        th_iv = th_poly(r_iv)
        key = "pos" if w_iv.lower() > 0 else "neg"
        groups[key].append((r_iv, th_iv))

    cond_rows = []
    details = {}
    for key in ("pos", "neg"):
        grp = groups[key]
        assert len(grp) in (1, 3), f"Unexpected real root count {len(grp)} for {key}"
        grp.sort(key=lambda pair: float(pair[1].center()))
        if len(grp) == 3:
            assert grp[0][1].upper() < grp[1][1].lower()
            assert grp[1][1].upper() < grp[2][1].lower()
        r_min = grp[0][0]
        row = []
        for elem in b_elems_N:
            val_iv = R_QQ(elem.list())(r_min)
            assert not (0 in val_iv)
            row.append(1 if val_iv.upper() < 0 else 0)
        cond_rows.append(row)
        details[key] = {"n_real_roots": len(grp), "r_min_theta": str(grp[0][1].center())}
    return cond_rows, details


def compute_local_kummer_conditions(
    K, bnf_K, f, w_in_K, L_abs, bnf_L, L_pol, L_var, K_to_L, theta_in_L, p_K_pari, p_int, b_elems_N, P_list_above
):
    """Compute exact F_2 linear condition rows at a finite prime p_K of K (dividing 2*disc(f))."""
    local_maps = []
    tot_dim = 0
    for P_pari in P_list_above:
        e_ram = int(P_pari[2])
        f_deg = int(P_pari[3])
        pi_L, pi_alg, M_pari, bid, even_idx, exp_dim, mod2_vec = build_local_mod2_map(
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
        # K_v is the unramified quadratic extension of Q_p.
        # For p == 2 with d = 1 mod 4, use the minimal polynomial of tau = (1 + w)/2,
        # namely t^2 - t + (1 - d)/4, which is irreducible mod 2.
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
        assert len(k_roots) == 2, f"Unexpected root count {len(k_roots)} at p={p_int}"
        gen_K = nf_elem_from_pari(K, pari.nfbasistoalg(bnf_K, p_K_pari[1]))
        chosen = None
        for r_k in k_roots:
            val_g = sum(QQ(c) * (r_k ** i) for i, c in enumerate(gen_K.list()))
            if val_g.valuation() > 0:
                chosen = r_k
                break
        assert chosen is not None, f"Failed to match split prime at p={p_int}"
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
            assert len(cs) == 2
            q_cs = [
                lift_qp_to_qq(c, Qp_field, p_int) if hasattr(c, "precision_absolute") else QQ(c)
                for c in cs
            ]
            q0 = q_cs[0] * scale
            q1 = q_cs[1] * scale
            # x_kv = q0 + q1 * tau_kv, where tau_kv = (1 + w_kv) / 2
            res_K = K(q0 + q1 / 2) + K(q1 / 2) * w_in_K
            diff = K_to_Kv(res_K) - x_kv
            assert diff == 0 or int(diff.valuation()) >= prec + min(0, v) - 5, (
                f"Bad approx_Kv_to_K diff val={diff.valuation()}, v={v}"
            )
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
            assert lm["e_ram"] * eff_prec > 2 * lm["e_ram"] + vP, (
                f"Need higher prec at p={p_int}: e={lm['e_ram']}, vP={vP}, eff_prec={eff_prec}"
            )
            vec.extend(lm["mod2_vec"](alpha))
        return V_A(vec)

    def encode_Kv_in_LP(r_Kv, lm):
        r_K = approx_Kv_to_K(r_Kv)
        return lm["mod2_vec"](K_to_L(r_K))

    found_vecs = []
    f_der_Kv = f_Kv_poly.derivative()
    for r_kv in f_roots_Kv:
        r_K = approx_Kv_to_K(r_kv)
        alpha_r = K_to_L(r_K) - theta_in_L
        a_pari = pari_elem_from_nf(L_pol, L_var, alpha_r)
        vals = [int(pari.nfeltval(bnf_L, a_pari, lm["P_pari"])) for lm in local_maps]
        hit = [i for i, v in enumerate(vals) if v > 80]
        assert len(hit) == 1, f"Expected unique matching prime for root at p={p_int}, vals={vals}"
        h_idx = hit[0]
        fp_r = f_der_Kv(r_kv)
        assert fp_r != 0 and int(fp_r.valuation()) < 40
        vec = []
        for i, lm in enumerate(local_maps):
            if i == h_idx:
                vec.extend(encode_Kv_in_LP(fp_r, lm))
            else:
                assert lm["e_ram"] * (prec - 20) > 2 * lm["e_ram"] + vals[i]
                vec.extend(lm["mod2_vec"](alpha_r))
        found_vecs.append(V_A(vec))

    def current_rank():
        return Matrix(GF(2), found_vecs).rank() if found_vecs else 0

    def try_x(x_kv):
        nonlocal found_vecs
        fx = f_Kv_poly(x_kv)
        if fx == 0:
            return
        if fx.is_square():
            v_obj = phi_v_point(x_kv)
            if v_obj not in V_A.subspace(found_vecs):
                found_vecs.append(v_obj)

    # Near infinity: x = p^{-2k} * u (for u a square, always yields local points for k >= 2)
    gen_O = tau_kv if is_inert else w_kv
    if current_rank() < dim_im:
        for k_pow in range(1, 12):
            if current_rank() >= dim_im:
                break
            pk = Kv(p_int) ** (-2 * k_pow)
            if is_inert:
                for a in range(1, 12):
                    for b in range(0, 8):
                        if a % p_int == 0 and b % p_int == 0:
                            continue
                        u = (Kv(a) + Kv(b) * gen_O) ** 2
                        try_x(pk * u)
                        if current_rank() >= dim_im:
                            break
                    if current_rank() >= dim_im:
                        break
            else:
                for a in range(1, 32):
                    if a % p_int == 0:
                        continue
                    try_x(pk * (Kv(a) ** 2))
                    if current_rank() >= dim_im:
                        break

    # Integral / non-square-unit scales near infinity and near affine elements
    if current_rank() < dim_im:
        for k_pow in range(1, 10):
            if current_rank() >= dim_im:
                break
            pk = Kv(p_int) ** (-2 * k_pow)
            if is_inert:
                for a in range(1, 12):
                    for b in range(0, 8):
                        if a % p_int == 0 and b % p_int == 0:
                            continue
                        try_x(pk * (Kv(a) + Kv(b) * gen_O))
                        if current_rank() >= dim_im:
                            break
                    if current_rank() >= dim_im:
                        break
            else:
                for a in range(1, 32):
                    if a % p_int == 0:
                        continue
                    try_x(pk * Kv(a))
                    if current_rank() >= dim_im:
                        break

    if current_rank() < dim_im:
        if is_inert:
            for a in range(-24, 25):
                for b in range(-12, 13):
                    try_x(Kv(a) + Kv(b) * gen_O)
                    if current_rank() >= dim_im:
                        break
                if current_rank() >= dim_im:
                    break
            for r_kv in f_roots_Kv:
                for k_pow in range(0, 10):
                    pk = Kv(p_int) ** k_pow
                    for a in range(-6, 7):
                        for b in range(-4, 5):
                            if a == 0 and b == 0:
                                continue
                            try_x(r_kv + pk * (Kv(a) + Kv(b) * gen_O))
                            if current_rank() >= dim_im:
                                break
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
    assert rk == dim_im, (
        f"Failed to span im(phi_v) at p={p_int}: got rank {rk} < expected {dim_im}, "
        f"dim_2tors={dim_2tors}, deg_Kv={deg_Kv}, tot_dim={tot_dim}"
    )

    M_im = Matrix(GF(2), found_vecs)
    H = M_im.right_kernel().basis_matrix()
    assert H.nrows() == tot_dim - dim_im and H.rank() == tot_dim - dim_im
    assert all(H * w == 0 for w in found_vecs)

    M_res = Matrix(GF(2), res_cols).transpose()
    cond_mat = H * M_res
    cond_rows = [[int(x) for x in row] for row in cond_mat.rows()]

    info = {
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
    return cond_rows, info


def run_unconditional_2descent(name, K, bnf_K, K_pol, K_var, ainvs, P_xy, Q_xy, bnf_L_cache):
    """Run fully unconditional 2-descent for E/K from certified bnf_K and bnf_L."""
    E = EllipticCurve(K, ainvs)
    P = E(P_xy)
    Q = E(Q_xy)
    w_in_K = K.gen()

    a1, a2, a3, a4, a6 = ainvs
    b2, b4, b6, b8 = E.b_invariants()
    T = polygen(K)
    f = T**3 + b2 * T**2 + 8 * b4 * T + 16 * b6
    assert all(c.is_integral() for c in f.list())
    assert f.is_irreducible()
    disc_f = f.discriminant()

    # Check exact map (x, y) -> (4x, 4(2y + a1 x + a3)) sends P and Q onto Y^2 = f(X)
    for pt in (P, Q):
        X_pt = 4 * pt[0]
        Y_pt = 4 * (2 * pt[1] + a1 * pt[0] + a3)
        assert Y_pt ** 2 == f(X_pt), f"{name}: point {pt} failed Y^2 = f(X) map"

    L_rel = K.extension(f, "th")
    L_abs = L_rel.absolute_field("a")
    poly_abs = pari.polredbest(L_abs.pari_polynomial())
    poly_key = str(poly_abs)

    R_QQ = PolynomialRing(QQ, "x")
    p_best_QQ = R_QQ([c.sage() for c in pari.Vecrev(poly_abs)])
    L_best = NumberField(p_best_QQ, "x")

    R_Lb = PolynomialRing(L_best, "u")
    K_roots = R_Lb(K.defining_polynomial().list()).roots(multiplicities=False)
    assert len(K_roots) >= 1
    K_to_L = None
    theta_in_L = None
    for wr in K_roots:
        f_in_Lb = R_Lb([sum(QQ(c) * (wr ** i) for i, c in enumerate(coeff.list())) for coeff in f.list()])
        th_roots = f_in_Lb.roots(multiplicities=False)
        for cand in th_roots:
            M_gen = Matrix(QQ, [list((wr ** i) * (cand ** j)) for i in range(2) for j in range(3)])
            if M_gen.rank() == 6:
                K_to_L = K.hom([wr], L_best)
                theta_in_L = cand
                break
        if K_to_L is not None:
            break
    assert K_to_L is not None and theta_in_L is not None
    assert sum(K_to_L(c) * (theta_in_L ** i) for i, c in enumerate(f.list())) == 0
    assert (K_to_L(w_in_K) ** 2) == K_to_L(w_in_K ** 2)

    if poly_key not in bnf_L_cache:
        bnf_L = pari.bnfinit(poly_abs, 1)
        clgp_GRH = str(bnf_member(bnf_L, "clgp"))
        cert = int(pari.bnfcertify(bnf_L))
        assert cert == 1, f"bnfcertify failed for {name}: {cert}"
        clgp_cert = str(bnf_member(bnf_L, "clgp"))
        assert clgp_GRH == clgp_cert
        disc_L = int(pari.nfdisc(poly_abs))
        disc_L_fac = assert_all_factors_prime(disc_L)
        bnf_L_cache[poly_key] = {
            "bnf": bnf_L,
            "poly_abs": poly_key,
            "degree": int(L_best.degree()),
            "disc": str(disc_L),
            "disc_factored_prime_verified": disc_L_fac,
            "signature": [int(s) for s in bnf_member(bnf_L, "sign")],
            "reg": str(bnf_member(bnf_L, "reg")),
            "fu_count": len(bnf_member(bnf_L, "fu")),
            "tu_order": int(bnf_member(bnf_L, "tu")[0]),
            "clgp_GRH": clgp_GRH,
            "clgp_cert": clgp_cert,
            "bnfcertify": cert,
        }
    L_rec = bnf_L_cache[poly_key]
    bnf_L = L_rec["bnf"]
    L_pol, L_var = nf_pol_and_var(bnf_L)

    # Determine S_K: all finite primes of K dividing 2 * disc(f)
    disc_f_norm_int = int(disc_f.norm())
    fac_2df = assert_all_factors_prime(2 * disc_f_norm_int)
    rat_primes = sorted(p for p, _ in fac_2df)
    S_K = []
    disc_f_pari = pari_elem_from_nf(K_pol, K_var, disc_f)
    for p in rat_primes:
        dec_K = pari.idealprimedec(bnf_K, p)
        assert sum(int(P_K[2]) * int(P_K[3]) for P_K in dec_K) == 2
        for P_K in dec_K:
            if p == 2 or int(pari.nfeltval(bnf_K, disc_f_pari, P_K)) > 0:
                S_K.append((p, P_K))

    # Determine S_L: all finite primes of L_best lying above primes in S_K
    S_L = []
    S_L_by_pK = []
    for p, P_K in S_K:
        gen_PK_K = nf_elem_from_pari(K, pari.nfbasistoalg(bnf_K, P_K[1]))
        gen_PK_L = K_to_L(gen_PK_K)
        id_PK_L = pari.idealadd(
            bnf_L,
            pari.idealhnf(bnf_L, p),
            pari.idealhnf(bnf_L, pari_elem_from_nf(L_pol, L_var, gen_PK_L)),
        )
        above = []
        for P_L in pari.idealprimedec(bnf_L, p):
            if int(pari.idealval(bnf_L, id_PK_L, P_L)) > 0:
                above.append(P_L)
        assert above, f"No primes of L above p={p}"
        expected_ef = 3 * int(P_K[2]) * int(P_K[3])
        got_ef = sum(int(P_L[2]) * int(P_L[3]) for P_L in above)
        assert got_ef == expected_ef, f"Bad prime decomposition sum at p={p}: {got_ef} != {expected_ef}"
        S_L_by_pK.append((p, P_K, above))
        S_L.extend(above)

    # Ensure no duplicates in S_L
    for i in range(len(S_L)):
        for j in range(i + 1, len(S_L)):
            assert pari.idealhnf(bnf_L, S_L[i]) != pari.idealhnf(bnf_L, S_L[j]), "Duplicate prime in S_L"

    L_basis, L_binfo, L_encode = build_unit_mod2_map(bnf_L, L_best, L_pol, L_var, S_L)
    K_basis, K_binfo, K_encode = build_unit_mod2_map(bnf_K, K, K_pol, K_var, [P_K for _, P_K in S_K])

    # Exact norm map N_{L/K}: L(S_L, 2) -> K(S_K, 2) over F_2
    M_Kth = Matrix(QQ, [list((K_to_L(w_in_K) ** i) * (theta_in_L ** j)) for i in range(2) for j in range(3)])
    M_Kth_inv = M_Kth.inverse()

    def rel_norm_L_to_K(alpha_L):
        mat = []
        for k in range(3):
            prod = alpha_L * (theta_in_L ** k)
            coords_Q = vector(QQ, list(prod)) * M_Kth_inv
            col = [coords_Q[j] + coords_Q[3 + j] * w_in_K for j in range(3)]
            mat.append(col)
        return Matrix(K, mat).transpose().determinant()

    norm_cols = []
    for b in L_basis:
        nb = rel_norm_L_to_K(b)
        assert nb.norm() == b.norm(), f"Rel norm mismatch: {nb.norm()} != {b.norm()}"
        norm_cols.append(K_encode(nb))

    M_norm = Matrix(GF(2), norm_cols).transpose()
    ker_N = M_norm.right_kernel()
    b_vecs_N = ker_N.basis()
    b_elems_N = []
    for kv in b_vecs_N:
        prod = L_best(1)
        for bit, elem in zip(kv, L_basis):
            if int(bit) == 1:
                prod *= elem
        b_elems_N.append(prod)

    r_roots, R_QQ = isolate_real_roots_RIF(L_best, poly_abs)
    real_rows, real_info = local_image_matrix_at_place_real(
        w_in_K, K_to_L, theta_in_L, r_roots, R_QQ, b_elems_N
    )

    all_cond_rows = list(real_rows)
    local_infos = []
    for p, P_K, above in S_L_by_pK:
        rows_p, info_p = compute_local_kummer_conditions(
            K, bnf_K, f, w_in_K, L_best, bnf_L, L_pol, L_var, K_to_L, theta_in_L, P_K, p, b_elems_N, above
        )
        all_cond_rows.extend(rows_p)
        local_infos.append(info_p)

    if all_cond_rows:
        M_cond = Matrix(GF(2), all_cond_rows)
        Sel_space = M_cond.right_kernel()
    else:
        Sel_space = VectorSpace(GF(2), len(b_elems_N))
    sel2_rank = int(Sel_space.dimension())

    def pt_to_L_vec(pt):
        X_pt = 4 * pt[0]
        alpha = K_to_L(X_pt) - theta_in_L
        return vector(GF(2), L_encode(alpha, allow_squares=True))

    vP_L = pt_to_L_vec(P)
    vQ_L = pt_to_L_vec(Q)
    assert M_norm * vP_L == 0 and M_norm * vQ_L == 0
    M_N_basis = Matrix(GF(2), b_vecs_N).transpose()
    vP_N = M_N_basis.solve_right(vP_L)
    vQ_N = M_N_basis.solve_right(vQ_L)
    assert vP_N in Sel_space and vQ_N in Sel_space, f"{name}: P or Q not in computed Sel^(2)!"
    pq_indep = (Matrix(GF(2), [vP_N, vQ_N]).rank() == 2)
    assert pq_indep, f"{name}: phi(P), phi(Q) not independent!"

    tors_ord = int(E.torsion_order())
    assert tors_ord == 1, f"{name}: expected torsion 1, got {tors_ord}"
    assert sel2_rank == 2, f"{name}: unexpected Sel^(2) rank {sel2_rank}!"

    return {
        "curve": name,
        "K_disc": int(K.discriminant()),
        "j_invariant": str(E.j_invariant()),
        "cond_norm": int(E.conductor().norm()),
        "disc_E_norm": str(E.discriminant().norm()),
        "disc_f_norm": str(disc_f_norm_int),
        "two_disc_f_norm_factored_prime_verified": fac_2df,
        "f_coeffs": [str(c) for c in f.list()],
        "L_field": {k: v for k, v in L_rec.items() if k != "bnf"},
        "dim_L_SL_2": len(L_basis),
        "dim_K_SK_2": len(K_basis),
        "dim_L_SL_2_N": len(b_elems_N),
        "real_conditions": real_info,
        "finite_conditions": local_infos,
        "selmer_2_rank": sel2_rank,
        "torsion_order": tors_ord,
        "P_Q_on_curve_and_cubic_model": True,
        "P_Q_in_Sel2_and_indep": pq_indep,
        "unconditional_rank": 2,
        "sha_2_rank": 0,
        "status": "UNCONDITIONAL",
    }
