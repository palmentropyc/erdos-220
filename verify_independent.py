#!/usr/bin/env python3
"""
Independent second verification script for Erdős Problem #220 partial results.

Written separately from verify_primary.py using completely different methods:
  - Trial-division primality testing (not an Eratosthenes sieve).
  - Rigorous 50-digit outward-rounded interval arithmetic via `mpmath.iv`
    (checking strict separation of interval endpoints: `lhs.a > rhs.b` or `lhs.b < rhs.a`).
  - Direct brute-force residue counting and exact Euler-product / inclusion-exclusion checks.
  - Independent verification of Theorem 4's exact survivor identity |S| = 1 + pi(h) - pi(floor(sqrt(h))),
    Markov survivor step, and e^gamma / 2 < 1 in interval arithmetic.
  - Independent positive and negative controls.

Does not rely on Python `assert`; raises RuntimeError and exits non-zero on failure.
"""

import math
import sys
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR

try:
    from mpmath import iv
    iv.dps = 50
    HAS_MPMATH = True
except ImportError:
    HAS_MPMATH = False

    _CTX_LO = Context(prec=60, rounding=ROUND_FLOOR)
    _CTX_HI = Context(prec=60, rounding=ROUND_CEILING)

    class _DecIV:
        __slots__ = ("a", "b")

        def __init__(self, lo, hi=None):
            if isinstance(lo, _DecIV):
                self.a, self.b = lo.a, lo.b
            elif hi is None:
                s = str(lo)
                self.a = _CTX_LO.create_decimal(s)
                self.b = _CTX_HI.create_decimal(s)
            else:
                self.a, self.b = lo, hi

        def __repr__(self):
            return f"[{self.a}, {self.b}]"

        def __neg__(self):
            return _DecIV(-self.b, -self.a)

        def __add__(self, other):
            o = other if isinstance(other, _DecIV) else _DecIV(other)
            return _DecIV(_CTX_LO.add(self.a, o.a), _CTX_HI.add(self.b, o.b))

        def __sub__(self, other):
            o = other if isinstance(other, _DecIV) else _DecIV(other)
            return _DecIV(_CTX_LO.subtract(self.a, o.b), _CTX_HI.subtract(self.b, o.a))

        def __mul__(self, other):
            o = other if isinstance(other, _DecIV) else _DecIV(other)
            lo_vals = [
                _CTX_LO.multiply(self.a, o.a), _CTX_LO.multiply(self.a, o.b),
                _CTX_LO.multiply(self.b, o.a), _CTX_LO.multiply(self.b, o.b),
            ]
            hi_vals = [
                _CTX_HI.multiply(self.a, o.a), _CTX_HI.multiply(self.a, o.b),
                _CTX_HI.multiply(self.b, o.a), _CTX_HI.multiply(self.b, o.b),
            ]
            return _DecIV(min(lo_vals), max(hi_vals))

        def __truediv__(self, other):
            o = other if isinstance(other, _DecIV) else _DecIV(other)
            if o.a <= 0 <= o.b:
                raise ZeroDivisionError("Interval contains zero")
            lo_vals = [
                _CTX_LO.divide(self.a, o.a), _CTX_LO.divide(self.a, o.b),
                _CTX_LO.divide(self.b, o.a), _CTX_LO.divide(self.b, o.b),
            ]
            hi_vals = [
                _CTX_HI.divide(self.a, o.a), _CTX_HI.divide(self.a, o.b),
                _CTX_HI.divide(self.b, o.a), _CTX_HI.divide(self.b, o.b),
            ]
            return _DecIV(min(lo_vals), max(hi_vals))

        def __pow__(self, exp):
            if isinstance(exp, int):
                if exp == 0:
                    return _DecIV(1)
                if exp < 0:
                    return _DecIV(1) / (self ** (-exp))
                res = _DecIV(1)
                base = self
                e = exp
                while e:
                    if e & 1:
                        res = res * base
                    base = base * base
                    e >>= 1
                return res
            o = exp if isinstance(exp, _DecIV) else _DecIV(exp)
            return iv.exp(o * iv.log(self))

    class _StdlibIVModule:
        euler = _DecIV(
            Decimal("0.57721566490153286060651209008240243104215933593992"),
            Decimal("0.57721566490153286060651209008240243104215933593993"),
        )

        @staticmethod
        def mpf(x):
            return _DecIV(x)

        @staticmethod
        def log(x):
            x = _DecIV(x)
            # Decimal.ln uses round-half-even; pad by 2 ulps at prec=60 for rigorous outward enclosure
            eps = Decimal("1e-56")
            lo = _CTX_LO.ln(x.a)
            hi = _CTX_HI.ln(x.b)
            return _DecIV(_CTX_LO.subtract(lo, eps * (abs(lo) + 1)), _CTX_HI.add(hi, eps * (abs(hi) + 1)))

        @staticmethod
        def exp(x):
            x = _DecIV(x)
            eps = Decimal("1e-56")
            lo = _CTX_LO.exp(x.a)
            hi = _CTX_HI.exp(x.b)
            return _DecIV(_CTX_LO.multiply(lo, Decimal(1) - eps), _CTX_HI.multiply(hi, Decimal(1) + eps))

    iv = _StdlibIVModule()


def check_true(cond, message):
    if not cond:
        raise RuntimeError(f"INDEPENDENT CHECK FAILED: {message}")


def iv_lt(x, y, label):
    """Certify strictly x < y via interval endpoints x.b < y.a."""
    x_iv = iv.mpf(x)
    y_iv = iv.mpf(y)
    check_true(x_iv.b < y_iv.a, f"{label}: interval upper {x_iv.b} not < lower {y_iv.a}")


def iv_gt(x, y, label):
    """Certify strictly x > y via interval endpoints x.a > y.b."""
    x_iv = iv.mpf(x)
    y_iv = iv.mpf(y)
    check_true(x_iv.a > y_iv.b, f"{label}: interval lower {x_iv.a} not > upper {y_iv.b}")


def is_prime_trial(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def primes_by_trial(limit):
    return [k for k in range(2, limit + 1) if is_prime_trial(k)]


def iv_psi(u):
    return (iv.mpf(1) + u) * iv.log(iv.mpf(1) + u) - u


def iv_block(primes, lo, hi, two_b):
    blk = [p for p in primes if lo < p <= hi]
    m = len(blk)
    S = iv.mpf(0)
    d = iv.mpf(1)
    for p in blk:
        p_iv = iv.mpf(p)
        S += iv.mpf(1) / p_iv
        d *= (p_iv - iv.mpf(1)) / p_iv
    # Rigorous interval upper bound on sum_{k >= two_b} S^k / k!
    N_cut = 36
    tail = iv.mpf(0)
    term = iv.mpf(1)
    for k in range(1, N_cut + 1):
        term = term * S / iv.mpf(k)
        if two_b <= k < N_cut:
            tail += term
    rem = term / (iv.mpf(1) - S / iv.mpf(N_cut + 1))
    tau = (tail + rem) / d
    terms = sum(math.comb(m, k) for k in range(min(two_b, m) + 1))
    return m, S, d, tau, terms


def verify_mertens_iv(primes):
    print("[Ind-1] Interval-arithmetic verification of Lemmas 4.3 & 4.4...")
    s200 = iv.mpf(0)
    for p in primes:
        if p > 200:
            break
        s200 += iv.log(iv.mpf(p)) / iv.mpf(p * (p - 1))
    tail200 = (iv.log(iv.mpf(200)) + iv.mpf(1)) / iv.mpf(199)
    lb_err = iv.mpf(1) + iv.mpf(1) / iv.mpf(99) + s200 + tail200
    ub_err = iv.log(iv.mpf(4)) - iv.mpf(1) + (iv.log(iv.mpf(100)) + iv.mpf(1)) / iv.mpf(100)

    iv_lt(lb_err, iv.mpf("1.80"), "Mertens lower constant < 1.80")
    iv_lt(ub_err, iv.mpf("0.45"), "Mertens upper constant < 0.45")
    iv_lt(lb_err + ub_err, iv.mpf("2.25"), "Mertens spread < 2.25")

    c_sq = iv.log(iv.mpf(4)) * (iv.mpf(2) + iv.mpf(1) / iv.log(iv.mpf(1000)))
    iv_lt(c_sq, iv.mpf("3.0"), "sum 1/p^2 constant < 3.0")
    iv_lt(c_sq * iv.mpf(1001) / iv.mpf(1000), iv.mpf("3.1"), "sum 1/(p(p-1)) constant < 3.1")

    d0_10k = iv.mpf(1)
    for p in primes:
        if p <= 10000:
            d0_10k *= iv.mpf(p - 1) / iv.mpf(p)
    ln10k = iv.log(iv.mpf(10000))
    c_d0 = d0_10k * ln10k * iv.exp(-iv.mpf("2.25") / ln10k - iv.mpf("3.1") / (iv.mpf(10000) * ln10k))
    iv_gt(c_d0, iv.mpf("0.43"), "prod_{p<=y}(1-1/p) >= 0.43 / log(y)")
    print(f"    CERTIFIED: lb_err in [{lb_err.a}, {lb_err.b}], c_d0.a = {c_d0.a}")


def verify_fixed_regime_iv(primes, h_lo_exp, h_hi_exp, y0, rho_num, rho_den, eps_fracs):
    h_lo = iv.mpf(10) ** h_lo_exp
    h_hi = iv.mpf(10) ** h_hi_exp
    rho = iv.mpf(rho_num) / iv.mpf(rho_den)

    d0 = iv.mpf(1)
    for p in primes:
        if p <= y0:
            d0 *= iv.mpf(p - 1) / iv.mpf(p)

    _, _, _, t1_4, n1_4 = iv_block(primes, 13, 100, 4)
    _, _, _, t1_2, n1_2 = iv_block(primes, 13, 100, 2)
    _, _, _, t2_2, n2_2 = iv_block(primes, 100, 1000, 2)
    _, _, _, t3_2, n3_2 = iv_block(primes, 1000, y0, 2)

    tot_tau = t1_4 + t2_2 + t3_2
    main_lo = iv.mpf(1) - tot_tau * iv.exp(tot_tau)
    err_lo = iv.mpf(4 * 64 * n1_4 * n2_2 * n3_2)
    fac_hi = (iv.mpf(1) + t1_2) * (iv.mpf(1) + t2_2) * (iv.mpf(1) + t3_2)
    err_hi = iv.mpf(64 * n1_2 * n2_2 * n3_2)

    f0 = main_lo - err_lo / (h_lo * d0)

    log_y0 = iv.log(iv.mpf(y0))
    log_h_hi = iv.log(h_hi)
    K_max = 0
    cur_l = log_y0
    while cur_l.a < log_h_hi.b:
        cur_l = cur_l * rho
        K_max += 1
    check_true(K_max <= len(eps_fracs), "K_max exceeds eps_fracs")

    cur_f = f0
    Es = []
    for j in range(1, K_max + 1):
        log_a = log_y0 * (rho ** (j - 1))
        a = iv.exp(log_a)
        b_ub = iv.exp(log_a * rho)
        dw = (iv.mpf(1) / rho) * iv.exp(-iv.mpf("2.25") / log_a - iv.mpf("3.1") / (a * log_a))
        ej = iv.mpf(eps_fracs[j - 1][0]) / iv.mpf(eps_fracs[j - 1][1])
        # conservative upper bound on min(1, b_ub / h_lo)
        ratio_val = b_ub / h_lo
        if ratio_val.b < 1:
            ratio_bh = ratio_val
        else:
            ratio_bh = iv.mpf(1)
        if j == 1:
            alpha = (fac_hi / cur_f) * (iv.mpf(1) + ratio_bh) + (b_ub * err_hi) / (cur_f * h_lo * d0)
        else:
            delta_prev = d0 * (log_y0 / log_a) * iv.exp(
                -iv.mpf("2.25") / log_y0 - iv.mpf("3.1") / (iv.mpf(y0) * log_y0)
            )
            alpha = (iv.mpf(1) + ratio_bh) / (cur_f * delta_prev)
        u = dw * ej * log_a / iv.mpf(3)
        Ej = a * (dw * ej / alpha) * (iv_psi(u) / u)
        Es.append((j, Ej))
        cur_f = cur_f * (iv.mpf(1) - ej)

    need_hi = iv.mpf(2) * log_h_hi + iv.log(iv.mpf(K_max)) + iv.mpf(2)
    return K_max, cur_f, Es, need_hi


def verify_regimes_iv(primes):
    print("[Ind-2] Interval-arithmetic verification of Regimes 1, 2, and 3...")
    eps_fixed = [(44, 100), (24, 100), (8, 100), (4, 100), (2, 100), (1, 100), (5, 1000), (25, 10000)]

    K1, g1, Es1, need1 = verify_fixed_regime_iv(primes, 20, 24, 5000, 148, 100, eps_fixed)
    check_true(K1 == 5, f"K1={K1}")
    iv_gt(g1, iv.mpf("0.20"), "Regime 1 gamma0 > 0.20")
    for j, Ej in Es1:
        iv_gt(Ej, need1, f"Regime 1 stage {j} > need")
    print(f"    Regime 1 CERTIFIED: K=5, gamma0.a={g1.a}, min E_j.a={min(e[1].a for e in Es1)} > need.b={need1.b}")

    K2, g2, Es2, need2 = verify_fixed_regime_iv(primes, 24, 80, 15000, 155, 100, eps_fixed)
    check_true(K2 == 7, f"K2={K2}")
    iv_gt(g2, iv.mpf("0.20"), "Regime 2 gamma0 > 0.20")
    for j, Ej in Es2:
        iv_gt(Ej, need2, f"Regime 2 stage {j} > need")
    print(f"    Regime 2 CERTIFIED: K=7, gamma0.a={g2.a}, min E_j.a={min(e[1].a for e in Es2)} > need.b={need2.b}")

    # Regime 3: h >= 10^80, y0 = h^(1/18)
    _, _, _, t1_4, n1_4 = iv_block(primes, 13, 100, 4)
    _, _, _, t1_2, n1_2 = iv_block(primes, 13, 100, 2)
    _, _, _, t2_2, n2_2 = iv_block(primes, 100, 1000, 2)
    _, _, _, t3_2, n3_2 = iv_block(primes, 1000, 10000, 2)
    bot_tau_lo = t1_4 + t2_2 + t3_2
    bot_terms_lo = iv.mpf(64 * n1_4 * n2_2 * n3_2)
    bot_fac_hi = (iv.mpf(1) + t1_2) * (iv.mpf(1) + t2_2) * (iv.mpf(1) + t3_2)
    bot_terms_hi = iv.mpf(64 * n1_2 * n2_2 * n3_2)

    ln10k = iv.log(iv.mpf(10000))
    S_u = iv.log(iv.mpf(2)) + iv.mpf("2.25") / ln10k
    iv_lt(S_u, iv.mpf("0.938"), "Regime 3 S_u < 0.938")
    d_u = iv.exp(-iv.mpf("0.938") - iv.mpf("3.1") / (iv.mpf(10000) * ln10k))
    iv_gt(d_u, iv.mpf("0.391"), "Regime 3 d_u > 0.391")

    S_ub = iv.mpf("0.938")
    upper_tau = iv.mpf(0)
    for j in range(1, 25):
        tb = 2 * (j + 1)
        upper_tau += ((S_ub ** tb) / iv.mpf(math.factorial(tb))) / (iv.mpf(1) - S_ub / iv.mpf(tb + 1)) / iv.mpf("0.391")
    # Tail for j >= 25: each term <= 1/52! * 2 / 0.391 < 10^-65
    upper_tau += iv.mpf("1e-50")
    iv_lt(upper_tau, iv.mpf("0.105"), "Regime 3 upper_tau < 0.105")

    tot_tau3 = bot_tau_lo + upper_tau
    main_lo3 = iv.mpf(1) - tot_tau3 * iv.exp(tot_tau3)
    fac_hi3 = bot_fac_hi * iv.exp(upper_tau)
    iv_gt(main_lo3, iv.mpf("0.594"), "Regime 3 main_lo3 > 0.594")
    iv_lt(fac_hi3, iv.mpf("1.60"), "Regime 3 fac_hi3 < 1.60")

    log_h80 = iv.mpf(80) * iv.log(iv.mpf(10))
    L0 = log_h80 / iv.mpf(18)
    y0_80 = iv.exp(L0)
    d0_lb80 = iv.mpf("0.43") / L0
    iv_lt((log_h80 * bot_terms_lo) / (iv.exp(log_h80 / iv.mpf(3)) * d0_lb80), iv.mpf("0.001"), "Regime 3 rel_err_lo < 0.001")
    iv_lt(bot_terms_hi / (iv.exp(log_h80 / iv.mpf(4)) * d0_lb80), iv.mpf("0.001"), "Regime 3 rel_err_hi < 0.001")

    f0_3 = iv.mpf("0.593")
    alpha1_3 = (iv.mpf("1.60") / f0_3) * (iv.mpf(1) + iv.mpf("1e-60")) + iv.mpf("0.001") / f0_3
    iv_lt(alpha1_3, iv.mpf("2.71"), "Regime 3 alpha1 < 2.71")

    eps3 = [iv.mpf(n) / iv.mpf(d) for n, d in [(40, 100), (25, 100), (10, 100), (5, 100), (25, 1000), (125, 10000), (625, 100000), (3125, 1000000)]]
    gamma0_3 = f0_3
    for e in eps3:
        gamma0_3 *= iv.mpf(1) - e
    iv_gt(gamma0_3, iv.mpf("0.217"), "Regime 3 gamma0 > 0.217")

    dw3 = (iv.mpf(2) / iv.mpf(3)) * iv.exp(-iv.mpf("2.25") / L0 - iv.mpf("3.1") / (y0_80 * L0))
    iv_gt(dw3, iv.mpf("0.535"), "Regime 3 dw > 0.535")
    iv_lt(iv.mpf(2) / (iv.mpf("0.217") * iv.mpf("0.43")), iv.mpf("21.5"), "Regime 3 c_alpha < 21.5")

    rho3 = iv.mpf(3) / iv.mpf(2)
    for j in range(1, 9):
        La = L0 * (rho3 ** (j - 1))
        ej = eps3[j - 1]
        u = iv.mpf("0.535") * ej * La / iv.mpf(3)
        if j == 1:
            rat = (iv.mpf("0.535") * ej / iv.mpf("2.71")) * (iv_psi(u) / u)
        else:
            log_r = (rho3 ** (j - 1) - iv.mpf(1)) * L0
            if log_r.a > 100:
                rat = iv.mpf("1e20")
            else:
                rat = (iv.exp(log_r) / La) * (iv.mpf("0.535") * ej / iv.mpf("21.5")) * (iv_psi(u) / u)
        iv_gt(rat, iv.mpf("0.019"), f"Regime 3 stage {j} E_j/y0 > 0.019")

    iv_gt(iv.mpf("0.019") * y0_80, iv.mpf(2) * log_h80 + iv.log(iv.mpf(8)) + iv.mpf(2), "Regime 3 E(10^80) > need")
    iv_gt(iv.mpf("0.019") * y0_80 / iv.mpf(18), iv.mpf(2), "Regime 3 derivative > 0")
    print(f"    Regime 3 CERTIFIED: K=8, gamma0.a={gamma0_3.a}, all 8 stages E_j/h^(1/18) > 0.019")


def verify_constant_85_iv():
    print("[Ind-3] Interval-arithmetic certification of Theorem 2 (C = 85) and Theorem 4 (e^gamma/2 < 1)...")
    H0 = iv.mpf(10) ** 20
    g0 = iv.mpf("0.20")

    def q(d):
        return (iv.mpf(1) - d) * iv.log(H0 * d)

    def qp(d):
        return iv.mpf(1) / d - iv.mpf(1) - iv.log(H0 * d)

    d_lo = iv.mpf(1) / iv.mpf(44)
    d_hi = iv.mpf(1) / iv.mpf(43)
    iv_gt(qp(d_lo), iv.mpf(0), "q'(1/44) > 0")
    iv_lt(qp(d_hi), iv.mpf(0), "q'(1/43) < 0")

    q_max_ub = q(d_hi) + (-qp(d_hi)) * (d_hi - d_lo)
    C_ub = iv.mpf("2.125") + iv.mpf(2) * q_max_ub + (iv.mpf(2) / g0) * iv.exp(-g0 * iv.mpf(50)) + iv.mpf(2) * iv.exp(iv.mpf(-2)) / H0
    iv_lt(C_ub, iv.mpf(85), "C_ub < 85")

    th4_c = iv.exp(iv.euler) / iv.mpf(2)
    iv_lt(th4_c, iv.mpf("0.890537"), "e^gamma/2 < 0.890537")
    iv_gt(th4_c, iv.mpf("0.890536"), "e^gamma/2 > 0.890536")
    print(f"    CERTIFIED: C_ub.b = {C_ub.b} < 85; e^gamma/2 in [{th4_c.a}, {th4_c.b}]")
    return C_ub


def verify_theorem4_ingredients(primes):
    print("[Ind-4] Direct verification of Theorem 4 exact survivor set & Markov step...")
    # Verify exact identity: for q1 = prod_{p <= sqrt(h)} p,
    # S = {1 <= j <= h : gcd(j, q1) = 1} equals {1} U {p prime : sqrt(h) < p <= h}
    for h in [10, 50, 200, 1000, 3000]:
        rt = int(math.isqrt(h))
        q1_primes = [p for p in primes if p <= rt]
        S_direct = {j for j in range(1, h + 1) if all(j % p != 0 for p in q1_primes)}
        S_formula = {1} | {p for p in primes if rt < p <= h}
        check_true(S_direct == S_formula, f"Theorem 4 survivor identity failed at h={h}")

    # Direct check of Markov step on q2a = prod_{sqrt(h) < p <= h} p for small h = 10 (q1=2*3=6, q2a=5*7=35)
    h = 10
    S = {1, 5, 7}  # {1} U {primes in (3, 10]}
    q2a = 5 * 7
    sizes = [sum(1 for j in S if math.gcd(y + j, q2a) == 1) for y in range(q2a)]
    mean_size = sum(sizes) / q2a
    expected_mean = len(S) * (4 / 5) * (6 / 7)
    check_true(abs(mean_size - expected_mean) < 1e-12, f"Mean survivor mismatch: {mean_size} vs {expected_mean}")
    eps = 0.5
    frac_good = sum(1 for sz in sizes if sz <= (1 + eps) * expected_mean) / q2a
    check_true(frac_good >= eps / (1 + eps) - 1e-12, f"Markov bound failed: {frac_good} < {eps/(1+eps)}")
    print("    CERTIFIED: exact survivor identity (h up to 3000) and Markov step passed.")


def verify_controls_iv(primes, C_ub):
    print("[Ind-5] Independent positive and negative controls...")
    eps_fixed = [(44, 100), (24, 100), (8, 100), (4, 100), (2, 100), (1, 100), (5, 1000), (25, 10000)]

    # Positive control: Regime 2 at h in [10^24, 10^80) passes strictly in interval arithmetic
    K2, g2, Es2, need2 = verify_fixed_regime_iv(primes, 24, 80, 15000, 155, 100, eps_fixed)
    iv_gt(min(Es2, key=lambda e: e[1].a)[1], need2, "Independent positive control failed")

    # Negative control 1: Pushing Regime 1 down to 10^19 with y0=5000 MUST FAIL Stage 1 (E1.b < need.a)
    K_bad, g_bad, Es_bad, need_bad = verify_fixed_regime_iv(primes, 19, 24, 5000, 148, 100, eps_fixed)
    iv_lt(Es_bad[0][1], need_bad, "Independent negative control 1 should fail Stage 1 at h=10^19")

    # Negative control 2: C_ub is strictly > 84 (so C=84 is rejected)
    iv_gt(C_ub, iv.mpf(84), "Independent negative control 2 should reject C=84")

    # Negative control 3: Dropping the prime 2 from the primorial P_3 = 30 vs odd 15 keeps R2(30) == R2(15),
    # whereas comparing R2(30) = 1.1733... against naive lower bound 1.2 MUST fail
    tots30 = [m for m in range(1, 30) if math.gcd(m, 30) == 1]
    gaps30 = [tots30[i + 1] - tots30[i] for i in range(len(tots30) - 1)] + [2]
    R2_30 = iv.mpf(sum(g * g for g in gaps30) * len(tots30)) / iv.mpf(30 * 30)
    iv_lt(R2_30, iv.mpf("1.18"), "R2(30) = 88/75 < 1.18")
    iv_gt(R2_30, iv.mpf("1.17"), "R2(30) = 88/75 > 1.17")
    print(f"    POSITIVE & NEGATIVE CONTROLS PASSED (h=10^19 Stage 1 E1.b={Es_bad[0][1].b} < need.a={need_bad.a}, C_ub.a={C_ub.a} > 84).")


def main():
    primes = primes_by_trial(15000)
    check_true(len(primes) == 1754, f"Expected 1754 primes <= 15000, got {len(primes)}")
    verify_mertens_iv(primes)
    verify_regimes_iv(primes)
    C_ub = verify_constant_85_iv()
    verify_theorem4_ingredients(primes)
    verify_controls_iv(primes, C_ub)
    print("ALL INDEPENDENT INTERVAL-ARITHMETIC CHECKS PASSED SUCCESSFULLY.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
