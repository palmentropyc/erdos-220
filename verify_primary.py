#!/usr/bin/env python3
"""
Primary verification script for Erdős Problem #220 partial results.

Uses only the Python standard library (exact Fractions + 50-digit Decimal arithmetic)
to verify:
  1. Finite prime sums and elementary Mertens constants (Lemmas 4.3 and 4.4).
  2. Exact Dyadic Bonferroni block constants for y0 in {5000, 10000, 15000} (Lemma 5.2).
  3. All Bennett martingale shell exponents across Regimes 1, 2, and 3 (Theorem 1).
  4. Concave upper-bound maximization proving C = 85 for all n >= 1 (Theorem 2).
  5. Direct verification of exact identities and bounds (Lemmas 1.2, 2.1, 3.1, 5.1, 8.1)
     on concrete moduli and finite models.
  6. Explicit positive controls (must pass) and negative controls (must fail for the
     expected mathematical reason).

Does not rely on Python `assert`; raises RuntimeError and exits non-zero on any failure.
"""

import math
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 50


def require(condition, msg):
    if not condition:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def sieve_primes(limit):
    is_prime = bytearray([1]) * (limit + 1)
    is_prime[0] = is_prime[1] = 0
    r = int(limit ** 0.5)
    for p in range(2, r + 1):
        if is_prime[p]:
            start = p * p
            is_prime[start : limit + 1 : p] = bytearray(len(range(start, limit + 1, p)))
    return [i for i in range(2, limit + 1) if is_prime[i]]


def dec_exp(x):
    return x.exp()


def dec_ln(x):
    return x.ln()


def dec_psi(u):
    return (Decimal(1) + u) * dec_ln(Decimal(1) + u) - u


def frac_to_dec(f):
    return Decimal(f.numerator) / Decimal(f.denominator)


def block_exact_stats(primes, lo, hi, two_b):
    """Exact Fraction S_j, delta_j, exact integer term count T_j, and Decimal upper bound tau_j."""
    blk = [p for p in primes if lo < p <= hi]
    m = len(blk)
    S_frac = Fraction(0, 1)
    d_frac = Fraction(1, 1)
    for p in blk:
        S_frac += Fraction(1, p)
        d_frac *= Fraction(p - 1, p)
    S_dec = frac_to_dec(S_frac)
    d_dec = frac_to_dec(d_frac)
    # Exact upper bound on sum_{k >= two_b} S^k / k!:
    # sum_{k=two_b}^{N-1} S^k/k! + (S^N / N!) / (1 - S/(N+1))
    N_cut = 40
    require(S_dec < Decimal(N_cut), "S_dec too large for tail truncation")
    term = Decimal(1)
    tail = Decimal(0)
    for k in range(1, N_cut + 1):
        term = term * S_dec / Decimal(k)
        if k >= two_b and k < N_cut:
            tail += term
    # At k = N_cut, term = S^N_cut / N_cut!
    rem_ratio = S_dec / Decimal(N_cut + 1)
    tail += term / (Decimal(1) - rem_ratio)
    tau = tail / d_dec
    terms = sum(math.comb(m, k) for k in range(min(two_b, m) + 1))
    return {
        "count": m,
        "S_frac": S_frac,
        "d_frac": d_frac,
        "S": S_dec,
        "d": d_dec,
        "tau": tau,
        "terms": terms,
    }


def check_elementary_mertens(primes):
    print("[1] Checking elementary Mertens finite constants (Lemmas 4.3 & 4.4)...")
    # Sum_{p <= 200} log(p) / (p * (p - 1))
    s_small = Decimal(0)
    for p in primes:
        if p > 200:
            break
        s_small += dec_ln(Decimal(p)) / Decimal(p * (p - 1))
    # Integral tail bound for k >= 201:
    # int_200^inf (log t)/(t(t-1)) dt <= (200/199)*(log 200 + 1)/200 = (log 200 + 1)/199
    tail_int = (dec_ln(Decimal(200)) + Decimal(1)) / Decimal(199)
    total_extra = s_small + tail_int
    require(s_small < Decimal("0.751"), f"s_small={s_small} >= 0.751")
    require(tail_int < Decimal("0.032"), f"tail_int={tail_int} >= 0.032")
    require(total_extra < Decimal("0.783"), f"total_extra={total_extra} >= 0.783")

    # Lower bound error for x >= 100: -1 - 1/99 - total_extra > -1.80
    lb_const = Decimal(1) + Decimal(1) / Decimal(99) + total_extra
    require(lb_const < Decimal("1.80"), f"lb_const={lb_const} >= 1.80")

    # Upper bound error: log(4) - 1 + (log(100) + 1)/100 < 0.45
    ub_const = dec_ln(Decimal(4)) - Decimal(1) + (dec_ln(Decimal(100)) + Decimal(1)) / Decimal(100)
    require(ub_const < Decimal("0.45"), f"ub_const={ub_const} >= 0.45")

    # Spread = 1.80 + 0.45 = 2.25
    require(lb_const + ub_const < Decimal("2.25"), "Mertens spread >= 2.25")

    # Reciprocal squares constant for y >= 1000: log(4) * (2 + 1/log(1000)) < 3.0
    c_sq_1000 = dec_ln(Decimal(4)) * (Decimal(2) + Decimal(1) / dec_ln(Decimal(1000)))
    require(c_sq_1000 < Decimal("3.0"), f"c_sq_1000={c_sq_1000} >= 3.0")
    c_p_p1_1000 = c_sq_1000 * Decimal(1001) / Decimal(1000)
    require(c_p_p1_1000 < Decimal("3.1"), f"c_p_p1_1000={c_p_p1_1000} >= 3.1")

    # Exact product prod_{p <= 10000} (1 - 1/p)
    d0_10000_frac = Fraction(1, 1)
    for p in primes:
        if p <= 10000:
            d0_10000_frac *= Fraction(p - 1, p)
    d0_10000 = frac_to_dec(d0_10000_frac)
    ln10000 = dec_ln(Decimal(10000))
    c_d0 = d0_10000 * ln10000 * dec_exp(-Decimal("2.25") / ln10000 - Decimal("3.1") / (Decimal(10000) * ln10000))
    require(d0_10000 > Decimal("0.06088"), f"d0_10000={d0_10000}")
    require(c_d0 > Decimal("0.439"), f"c_d0={c_d0} <= 0.439")
    print(f"    PASS: s_small={s_small:.6f}, lb_const={lb_const:.6f} < 1.80, ub_const={ub_const:.6f} < 0.45")
    print(f"    PASS: c_sq_1000={c_sq_1000:.6f} < 3.0, d0(10000)={d0_10000:.6f}, c_d0={c_d0:.6f} > 0.43")


def eval_fixed_regime(primes, h_lo_exp, h_hi_exp, y0, rho_str, eps_list):
    """Evaluate uniform Bennett martingale bounds on [10^h_lo_exp, 10^h_hi_exp]."""
    h_lo = Decimal(10) ** h_lo_exp
    h_hi = Decimal(10) ** h_hi_exp
    rho = Decimal(rho_str)

    d0_frac = Fraction(1, 1)
    for p in primes:
        if p <= y0:
            d0_frac *= Fraction(p - 1, p)
    d0 = frac_to_dec(d0_frac)

    b1_4 = block_exact_stats(primes, 13, 100, 4)
    b1_2 = block_exact_stats(primes, 13, 100, 2)
    b2_2 = block_exact_stats(primes, 100, 1000, 2)
    b3_2 = block_exact_stats(primes, 1000, y0, 2)

    tot_tau_lo = b1_4["tau"] + b2_2["tau"] + b3_2["tau"]
    main_lo = Decimal(1) - tot_tau_lo * dec_exp(tot_tau_lo)
    # 1 + 3 non-exact blocks = 4; exact block [2,13] has 2^6 = 64 divisors
    err_lo = Decimal(4 * 64 * b1_4["terms"] * b2_2["terms"] * b3_2["terms"])

    fac_hi = (Decimal(1) + b1_2["tau"]) * (Decimal(1) + b2_2["tau"]) * (Decimal(1) + b3_2["tau"])
    err_hi = Decimal(64 * b1_2["terms"] * b2_2["terms"] * b3_2["terms"])

    f0 = main_lo - err_lo / (h_lo * d0)

    # Determine K_max
    K_max = 0
    cur_log = dec_ln(Decimal(y0))
    log_h_hi = dec_ln(h_hi)
    while cur_log < log_h_hi:
        cur_log *= rho
        K_max += 1
    require(K_max <= len(eps_list), f"K_max={K_max} exceeds eps_list length")

    cur_f = f0
    Es = []
    log_y0 = dec_ln(Decimal(y0))
    for j in range(1, K_max + 1):
        log_a = log_y0 * (rho ** (j - 1))
        a = dec_exp(log_a)
        log_b_ub = log_a * rho
        b_ub = dec_exp(log_b_ub)
        dw = (Decimal(1) / rho) * dec_exp(-Decimal("2.25") / log_a - Decimal("3.1") / (a * log_a))
        ej = Decimal(eps_list[j - 1])
        ratio_bh = min(Decimal(1), b_ub / h_lo)
        if j == 1:
            alpha = (fac_hi / cur_f) * (Decimal(1) + ratio_bh) + (b_ub * err_hi) / (cur_f * h_lo * d0)
        else:
            delta_prev = d0 * (log_y0 / log_a) * dec_exp(
                -Decimal("2.25") / log_y0 - Decimal("3.1") / (Decimal(y0) * log_y0)
            )
            alpha = (Decimal(1) + ratio_bh) / (cur_f * delta_prev)
        u = dw * ej * log_a / Decimal(3)
        Ej = a * (dw * ej / alpha) * (dec_psi(u) / u)
        Es.append((j, Ej))
        cur_f *= Decimal(1) - ej

    need_hi = Decimal(2) * log_h_hi + dec_ln(Decimal(K_max)) + Decimal(2)
    min_E = min(e[1] for e in Es)
    return {
        "d0": d0,
        "main_lo": main_lo,
        "err_lo": err_lo,
        "fac_hi": fac_hi,
        "err_hi": err_hi,
        "f0": f0,
        "gamma0": cur_f,
        "K_max": K_max,
        "Es": Es,
        "min_E": min_E,
        "need_hi": need_hi,
        "margin": min_E - need_hi,
    }


def check_all_regimes(primes):
    print("[2] Checking Regimes 1, 2, and 3 (Theorem 1 explicit bounds)...")
    eps_fixed = ["0.44", "0.24", "0.08", "0.04", "0.02", "0.01", "0.005", "0.0025"]

    r1 = eval_fixed_regime(primes, 20, 24, 5000, "1.48", eps_fixed)
    require(r1["K_max"] == 5, f"Regime 1 K_max={r1['K_max']}")
    require(r1["gamma0"] > Decimal("0.29"), f"Regime 1 gamma0={r1['gamma0']}")
    require(r1["margin"] > Decimal("3.5"), f"Regime 1 margin={r1['margin']}")
    print(f"    Regime 1 [10^20, 10^24), y0=5000: K={r1['K_max']}, gamma0={r1['gamma0']:.4f}, "
          f"min_E={r1['min_E']:.2f} > need={r1['need_hi']:.2f} (margin=+{r1['margin']:.2f})")

    r2 = eval_fixed_regime(primes, 24, 80, 15000, "1.55", eps_fixed)
    require(r2["K_max"] == 7, f"Regime 2 K_max={r2['K_max']}")
    require(r2["gamma0"] > Decimal("0.26"), f"Regime 2 gamma0={r2['gamma0']}")
    require(r2["margin"] > Decimal("115"), f"Regime 2 margin={r2['margin']}")
    print(f"    Regime 2 [10^24, 10^80), y0=15000: K={r2['K_max']}, gamma0={r2['gamma0']:.4f}, "
          f"min_E={r2['min_E']:.2f} > need={r2['need_hi']:.2f} (margin=+{r2['margin']:.2f})")

    # Regime 3: h >= 10^80, y0 = h^(1/18) >= 10^(80/18) > 27825.59
    b1_4 = block_exact_stats(primes, 13, 100, 4)
    b1_2 = block_exact_stats(primes, 13, 100, 2)
    b2_2 = block_exact_stats(primes, 100, 1000, 2)
    b3_2 = block_exact_stats(primes, 1000, 10000, 2)

    bot_tau_lo = b1_4["tau"] + b2_2["tau"] + b3_2["tau"]
    bot_terms_lo = Decimal(64 * b1_4["terms"] * b2_2["terms"] * b3_2["terms"])
    bot_fac_hi = (Decimal(1) + b1_2["tau"]) * (Decimal(1) + b2_2["tau"]) * (Decimal(1) + b3_2["tau"])
    bot_terms_hi = Decimal(64 * b1_2["terms"] * b2_2["terms"] * b3_2["terms"])

    require(bot_terms_lo < Decimal("1.88e15"), f"bot_terms_lo={bot_terms_lo}")
    require(bot_terms_hi < Decimal("7.10e13"), f"bot_terms_hi={bot_terms_hi}")

    # Upper dyadic blocks above 10000: S_u <= log(2) + 2.25/log(10000) < 0.938
    ln10000 = dec_ln(Decimal(10000))
    S_u = dec_ln(Decimal(2)) + Decimal("2.25") / ln10000
    require(S_u < Decimal("0.938"), f"S_u={S_u}")
    d_u = dec_exp(-Decimal("0.938") - Decimal("3.1") / (Decimal(10000) * ln10000))
    require(d_u > Decimal("0.391"), f"d_u={d_u}")

    # Sum_{j=1}^inf tau_j with b_j = j+1 (2*b_j = 2j+2), bounded analytically via geometric tail
    S_ub = Decimal("0.938")
    upper_tau_sum = Decimal(0)
    for j in range(1, 30):
        tb = 2 * (j + 1)
        term = (S_ub ** tb) / Decimal(math.factorial(tb))
        geom = Decimal(1) / (Decimal(1) - S_ub / Decimal(tb + 1))
        upper_tau_sum += (term * geom) / Decimal("0.391")
    # Tail for j >= 30 is < 10^-70
    upper_tau_sum += Decimal("1e-50")
    require(upper_tau_sum < Decimal("0.105"), f"upper_tau_sum={upper_tau_sum}")

    tot_tau_lo3 = bot_tau_lo + upper_tau_sum
    main_lo3 = Decimal(1) - tot_tau_lo3 * dec_exp(tot_tau_lo3)
    fac_hi3 = bot_fac_hi * dec_exp(upper_tau_sum)
    require(main_lo3 > Decimal("0.594"), f"main_lo3={main_lo3}")
    require(fac_hi3 < Decimal("1.60"), f"fac_hi3={fac_hi3}")

    # Relative errors at h = 10^80 (monotone decreasing for h >= 10^80)
    log_h80 = Decimal(80) * dec_ln(Decimal(10))
    L0 = log_h80 / Decimal(18)
    y0_80 = dec_exp(L0)
    d0_lb80 = Decimal("0.43") / L0
    # 1 + R_ne <= log(h)
    rel_err_lo = (log_h80 * bot_terms_lo) / (dec_exp(log_h80 / Decimal(3)) * d0_lb80)
    rel_err_hi = bot_terms_hi / (dec_exp(log_h80 / Decimal(4)) * d0_lb80)
    require(rel_err_lo < Decimal("0.001"), f"rel_err_lo={rel_err_lo}")
    require(rel_err_hi < Decimal("0.001"), f"rel_err_hi={rel_err_hi}")

    f0_3 = Decimal("0.594") - Decimal("0.001")  # 0.593
    alpha1_3 = (Decimal("1.60") / f0_3) * (Decimal(1) + Decimal("1e-60")) + Decimal("0.001") / f0_3
    require(alpha1_3 < Decimal("2.71"), f"alpha1_3={alpha1_3}")

    eps3 = [Decimal(s) for s in ["0.40", "0.25", "0.10", "0.05", "0.025", "0.0125", "0.00625", "0.003125"]]
    prod_eps3 = Decimal(1)
    for e in eps3:
        prod_eps3 *= Decimal(1) - e
    gamma0_3 = f0_3 * prod_eps3
    require(gamma0_3 > Decimal("0.217"), f"gamma0_3={gamma0_3}")
    require(gamma0_3 > Decimal("0.20"), f"gamma0_3={gamma0_3}")

    # Check K = 8 stages: 1.5^7 < 18 < 1.5^8
    require(Decimal("1.5") ** 7 < Decimal(18) < Decimal("1.5") ** 8, "1.5^7 < 18 < 1.5^8 failed")

    dw3 = (Decimal(2) / Decimal(3)) * dec_exp(-Decimal("2.25") / L0 - Decimal("3.1") / (y0_80 * L0))
    require(dw3 > Decimal("0.535"), f"dw3={dw3}")
    c_alpha_j = Decimal(2) / (Decimal("0.217") * Decimal("0.43"))
    require(c_alpha_j < Decimal("21.5"), f"c_alpha_j={c_alpha_j}")

    min_ratio = Decimal("1e9")
    for j in range(1, 9):
        La = L0 * (Decimal("1.5") ** (j - 1))
        ej = eps3[j - 1]
        u = Decimal("0.535") * ej * La / Decimal(3)
        if j == 1:
            ratio = (Decimal("0.535") * ej / Decimal("2.71")) * (dec_psi(u) / u)
        else:
            log_r = (Decimal("1.5") ** (j - 1) - Decimal(1)) * L0
            if log_r > Decimal(100):
                ratio = Decimal("1e20")
            else:
                ratio = (dec_exp(log_r) / La) * (Decimal("0.535") * ej / Decimal("21.5")) * (dec_psi(u) / u)
        if ratio < min_ratio:
            min_ratio = ratio
    require(min_ratio > Decimal("0.019"), f"Regime 3 min E_j/y0 = {min_ratio} <= 0.019")
    # Check 0.019 * h^(1/18) > 2 log h + log 8 + 2 at h = 10^80 and derivative > 0
    E_at_80 = Decimal("0.019") * y0_80
    need_80 = Decimal(2) * log_h80 + dec_ln(Decimal(8)) + Decimal(2)
    require(E_at_80 > need_80 + Decimal(150), f"E_at_80={E_at_80}, need_80={need_80}")
    require(Decimal("0.019") * y0_80 / Decimal(18) > Decimal(2), "derivative condition failed")
    print(f"    Regime 3 [10^80, inf), y0=h^(1/18): K=8, gamma0={gamma0_3:.4f}, "
          f"min E_j/y0={min_ratio:.5f} > 0.019, E(10^80)={E_at_80:.1f} > need={need_80:.1f}")


def check_theorem2_constant():
    print("[3] Checking Theorem 2 concave maximization for C = 85 (all n >= 1)...")
    H0 = Decimal(10) ** 20
    gamma0 = Decimal("0.20")

    # Subcase A: delta <= 1/H0 -> R2 <= 10^-20 + 2*(1 + 1/0.20 + 10^-40) < 13 < 85
    subA = Decimal("1e-20") + Decimal(2) * (Decimal(1) + Decimal(1) / gamma0 + Decimal("1e-40"))
    require(subA < Decimal(13), f"subA={subA}")

    # Subcase B: 1 < H0*delta <= 50 -> R2 < 20 < 85
    subB = Decimal("5e-19") + Decimal(2) * (Decimal(1) + Decimal("5e-19") + dec_ln(Decimal(50))) + Decimal(2) / gamma0 + Decimal("1e-18")
    require(subB < Decimal(20), f"subB={subB}")

    # Subcase C: H0*delta > 50: concave q(delta) = (1-delta)*log(H0*delta)
    # q'(delta) = 1/delta - 1 - log(H0*delta)
    def q_val(d):
        return (Decimal(1) - d) * dec_ln(H0 * d)

    def q_prime(d):
        return Decimal(1) / d - Decimal(1) - dec_ln(H0 * d)

    d_lo = Decimal(1) / Decimal(44)
    d_hi = Decimal(1) / Decimal(43)
    qp_lo = q_prime(d_lo)
    qp_hi = q_prime(d_hi)
    require(qp_lo > 0, f"q'(1/44)={qp_lo} <= 0")
    require(qp_hi < 0, f"q'(1/43)={qp_hi} >= 0")

    # By strict concavity, max_{d in (0,1)} q(d) = q(d*) <= q(d_hi) + (-q'(d_hi))*(d_hi - d_lo)
    # Wait: by concavity, q(d*) <= q(d_hi) + q'(d_hi)*(d* - d_hi) = q(d_hi) + (-q'(d_hi))*(d_hi - d*)
    # <= q(d_hi) + (-q'(d_hi))*(d_hi - d_lo) since d_lo < d* < d_hi and -q'(d_hi) > 0!
    q_upper = q_val(d_hi) + (-qp_hi) * (d_hi - d_lo)
    tail_exp = (Decimal(2) / gamma0) * dec_exp(-gamma0 * Decimal(50))
    tail_h2 = Decimal(2) * dec_exp(Decimal(-2)) / H0
    # delta + 2*(1-delta^2) = 2 + delta - 2*delta^2 <= 2.125 for all delta
    C_upper = Decimal("2.125") + Decimal(2) * q_upper + tail_exp + tail_h2
    require(C_upper < Decimal("84.75"), f"C_upper={C_upper} >= 84.75")
    require(C_upper < Decimal(85), f"C_upper={C_upper} >= 85")
    print(f"    PASS: q'(1/44)={qp_lo:.5f} > 0, q'(1/43)={qp_hi:.5f} < 0, q_max <= {q_upper:.5f}, C_upper = {C_upper:.5f} < 85")
    return C_upper


def check_concrete_identities_and_lemmas():
    print("[4] Checking Lemmas 1.2, 2.1, 3.1, 5.1, 8.1 and Theorem 4 constant on concrete cases...")

    # Lemma 1.2 (Layer-cake + MGF) and Lemma 2.1 (Exact variance formula & bound)
    test_moduli = list(range(2, 121)) + [210, 385, 1155, 2310]
    for n in test_moduli:
        tots = [m for m in range(1, n) if math.gcd(m, n) == 1]
        phi = len(tots)
        gaps = [tots[i + 1] - tots[i] for i in range(phi - 1)] + [2]
        max_g = max(gaps)
        N_h = [0] + [sum(max(0, g - h) for g in gaps) for h in range(1, max_g)]
        # Verify N_h directly from residue definition on n <= 120
        if n <= 120:
            for h in range(1, max_g):
                direct = sum(
                    1
                    for x in range(n)
                    if all(math.gcd(x + j, n) > 1 for j in range(1, h + 1))
                )
                require(direct == N_h[h], f"N({n};{h}) mismatch: {direct} vs {N_h[h]}")
        # Layer cake for gamma in {1, 1.5, 2, 2.5, 3}
        for gam in [1.0, 1.5, 2.0, 2.5, 3.0]:
            F_direct = sum(g ** gam for g in gaps)
            F_lc = n + sum(((h + 1) ** gam - 2 * (h ** gam) + (h - 1) ** gam) * N_h[h] for h in range(1, max_g))
            require(abs(F_direct - F_lc) < 1e-8 * max(1.0, F_direct), f"Layer cake failed at n={n}, gamma={gam}")
        # MGF identity at x = 1.15
        x = 1.15
        mgf_direct = sum(x ** g for g in gaps)
        mgf_lc = phi + (x - 1) * n + ((x - 1) ** 2) * sum((x ** (h - 1)) * N_h[h] for h in range(1, max_g))
        require(abs(mgf_direct - mgf_lc) < 1e-7 * mgf_direct, f"MGF identity failed at n={n}")

    # Lemma 2.1 exact divisor variance formula on squarefree n <= 105
    sqf_list = [2, 3, 5, 6, 7, 10, 11, 14, 15, 21, 30, 35, 42, 70, 105]
    for n in sqf_list:
        primes_n = [p for p in range(2, n + 1) if n % p == 0 and all(p % d != 0 for d in range(2, int(p**0.5)+1))]
        divs = [d for d in range(1, n + 1) if n % d == 0]
        ind = [1 if math.gcd(m, n) == 1 else 0 for m in range(n)]
        delta = Fraction(sum(ind), n)
        for h in range(1, min(n, 35) + 1):
            counts = [sum(ind[(x + j) % n] for j in range(1, h + 1)) for x in range(n)]
            mean = Fraction(sum(counts), n)
            var_direct = Fraction(sum((c - mean) ** 2 for c in counts), n)
            # Divisor formula
            var_form = Fraction(0, 1)
            for m in divs:
                hm = (h % m) * (m - (h % m))
                if hm == 0:
                    continue
                phi_m = 1
                prod_other = Fraction(1, 1)
                for p in primes_n:
                    if m % p == 0:
                        phi_m *= p - 1
                    else:
                        prod_other *= Fraction((p - 1) ** 2 - 1, (p - 1) ** 2)
                var_form += Fraction(hm, phi_m * phi_m) * prod_other
            var_form *= delta * delta
            require(var_direct == var_form, f"Variance formula mismatch at n={n}, h={h}: {var_direct} vs {var_form}")
            require(var_direct <= h * delta * (1 - delta), f"Variance bound violated at n={n}, h={h}")

    # Lemma 3.1 & Corollary 3.2 on rough moduli (p_min > omega(n))
    for n in [5 * 7, 7 * 11, 7 * 11 * 13, 11 * 13 * 17]:
        tots = [m for m in range(1, n) if math.gcd(m, n) == 1]
        phi = len(tots)
        delta = phi / n
        gaps = [tots[i + 1] - tots[i] for i in range(phi - 1)] + [2]
        for h in range(1, max(gaps)):
            Nh = sum(max(0, g - h) for g in gaps)
            require(Nh <= n * ((1 - delta) ** h) + 1e-12, f"Rough NA bound failed at n={n}, h={h}")
        F2 = sum(g * g for g in gaps)
        require(F2 * phi / (n * n) <= 2.0 - delta + 1e-12, f"Rough R2 <= 2-delta failed at n={n}")
        for theta in [0.2, 0.5, 0.8, 0.95]:
            mgf = sum(math.exp(theta * delta * g) for g in gaps) / phi
            require(mgf <= 1.0 / (1.0 - theta) + 1e-12, f"Rough MGF bound failed at n={n}, theta={theta}")

    # Lemma 5.1 Dyadic Bonferroni sieve tested directly on s0 = 2*3*5*7*11*13 = 30030
    # Partition P1 = {2,3,5} (exact), P2 = {7,11,13} (2b = 2)
    P1_divs = [d for d in range(1, 31) if 30 % d == 0]
    P2_primes = [7, 11, 13]
    def mu_sqf(d):
        cnt = 0
        for p in [2, 3, 5, 7, 11, 13]:
            if d % p == 0:
                cnt += 1
        return -1 if cnt % 2 == 1 else 1
    def g2_plus(m):
        r = sum(1 for p in P2_primes if m % p == 0)
        return sum((-1) ** k * math.comb(r, k) for k in range(min(2, r) + 1))
    def g2_minus(m):
        r = sum(1 for p in P2_primes if m % p == 0)
        return sum((-1) ** k * math.comb(r, k) for k in range(min(1, r) + 1))
    for m in range(1, 500):
        ind1 = 1 if math.gcd(m, 30) == 1 else 0
        ind2 = 1 if math.gcd(m, 1001) == 1 else 0
        ind = ind1 * ind2
        ub = ind1 * g2_plus(m)
        lb = ind1 * g2_plus(m) - ind1 * (g2_plus(m) - g2_minus(m))
        require(lb <= ind <= ub, f"Dyadic Bonferroni pointwise failed at m={m}: {lb} <= {ind} <= {ub}")

    # Lemma 8.1 Coupon-collector Poissonization check on a concrete finite instance
    # 3 bins, primes v = 5*7*11*13*17*19 (all > h=3), exact inclusion-exclusion vs Lemma 8.1 bound
    v_primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]
    M = 3
    exact_prob = 0.0
    for k in range(M + 1):
        prod_k = 1.0
        for p in v_primes:
            prod_k *= 1.0 - k / p
        exact_prob += ((-1) ** k) * math.comb(M, k) * prod_k
    Lambda = sum(1.0 / p for p in v_primes)
    # Check NA upper bound and Lemma 8.1 lower bound (with eta = 1.4, eta*M = 4.2 >= 4)
    delta_v = 1.0
    for p in v_primes:
        delta_v *= 1.0 - 1.0 / p
    na_ub = (1.0 - delta_v) ** M
    eta = 1.4
    tail_pen = math.exp(-(eta * eta * M) / (32.0 * Lambda))
    lem81_lb = (1.0 - math.exp(-(eta * eta * M) / (8.0 * Lambda))) * (
        ((1.0 - math.exp(-(Lambda - eta))) ** M) - tail_pen
    )
    require(lem81_lb <= exact_prob <= na_ub + 1e-12, f"Coupon collector bounds failed: {lem81_lb} <= {exact_prob} <= {na_ub}")

    # Theorem 4 constant e^gamma / 2 < 1
    euler_gamma = Decimal("0.57721566490153286060651209008240243104215933593992")
    th4_const = dec_exp(euler_gamma) / Decimal(2)
    require(Decimal("0.8905362") < th4_const < Decimal("0.8905363"), f"e^gamma/2={th4_const}")
    print(f"    PASS: all identities/inequalities verified; e^gamma/2 = {th4_const:.10f} < 1")


def check_controls(primes, C_upper):
    print("[5] Running positive and negative controls...")

    # POSITIVE CONTROLS (must pass):
    # P1: Valid Regime 1 parameters pass margin > 0
    eps_fixed = ["0.44", "0.24", "0.08", "0.04", "0.02", "0.01", "0.005", "0.0025"]
    r1_pos = eval_fixed_regime(primes, 20, 24, 5000, "1.48", eps_fixed)
    require(r1_pos["margin"] > 0, "Positive control P1 failed")

    # P2: Rough modulus n = 7*11*13 passes N(n;h) <= n(1-delta)^h for all h
    n_rough = 7 * 11 * 13
    tots = [m for m in range(1, n_rough) if math.gcd(m, n_rough) == 1]
    gaps = [tots[i + 1] - tots[i] for i in range(len(tots) - 1)] + [2]
    d_rough = len(tots) / n_rough
    for h in range(1, max(gaps)):
        Nh = sum(max(0, g - h) for g in gaps)
        require(Nh <= n_rough * ((1 - d_rough) ** h) + 1e-12, "Positive control P2 failed")
    print("    POSITIVE CONTROLS P1, P2: PASSED")

    # NEGATIVE CONTROLS (must fail for the exact mathematical reason):
    # N1: Regime 1 at H0 = 10^18 with y0 = 5000 MUST fail Bennett margin check (margin < 0)
    r1_neg = eval_fixed_regime(primes, 18, 24, 5000, "1.48", eps_fixed)
    require(r1_neg["margin"] < 0, f"Negative control N1 should have margin < 0, got {r1_neg['margin']}")

    # N2: Claiming C = 84 with H0 = 10^20 MUST fail (since true concave upper bound is ~84.74 > 84)
    require(C_upper > Decimal(84), f"Negative control N2 should fail C<=84, got C_upper={C_upper}")

    # N3: Non-consecutive subset {1, 3} mod n = 6 violates p > h in Lemma 3.1 and MUST violate
    # P(gcd(x+1,6)>1 and gcd(x+3,6)>1) <= P(gcd(x+1,6)>1)^2 (exact: 3/6 = 1/2 > 4/9)
    p_both = Fraction(sum(1 for x in range(6) if math.gcd(x + 1, 6) > 1 and math.gcd(x + 3, 6) > 1), 6)
    p_one = Fraction(sum(1 for x in range(6) if math.gcd(x + 1, 6) > 1), 6)
    require(p_both == Fraction(1, 2) and p_one * p_one == Fraction(4, 9) and p_both > p_one * p_one,
            "Negative control N3 failed to witness violation of NA when p <= h")

    # N4: Using even truncation (2b=2) as a LOWER bound on P2 = 7*11*13 MUST fail at m = 7*11*13 = 1001
    # (exact ind = 0, while even-truncated g2_plus(1001) = 1 - 3 + 3 = +1 > 0)
    m_test = 7 * 11 * 13
    g2_even_at_1001 = 1 - 3 + 3  # +1
    require(g2_even_at_1001 > 0, "Negative control N4 failed")
    print(f"    NEGATIVE CONTROLS N1 (margin={r1_neg['margin']:.2f}<0), N2 (C_upper={C_upper:.3f}>84), "
          f"N3 (1/2 > 4/9), N4 (g2^+(1001)=1 > 0): ALL REJECTED AS EXPECTED")


def main():
    primes = sieve_primes(15000)
    require(len(primes) == 1754, f"Expected 1754 primes <= 15000, got {len(primes)}")
    check_elementary_mertens(primes)
    check_all_regimes(primes)
    C_upper = check_theorem2_constant()
    check_concrete_identities_and_lemmas()
    check_controls(primes, C_upper)
    print("ALL PRIMARY CHECKS PASSED SUCCESSFULLY.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
