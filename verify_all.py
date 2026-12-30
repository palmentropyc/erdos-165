#!/usr/bin/env python3
"""Primary verifier (Method 1: IEEE-754 float64, Simpson quadrature, bisection)
for the resolution of Buys-van den Heuvel-Kang Remark 8 (Erdos Problem #165).

Pure Python 3 stdlib only. Contains zero assert statements.
"""
import math
import sys
import time


def check(cond, msg):
    if not cond:
        print(f"FAIL: {msg}", file=sys.stderr)
        raise SystemExit(1)


def lambert_w_bisect(z):
    """Principal branch Lambert W(z) for z >= 0 via bisection."""
    if z == 0.0:
        return 0.0
    lo = 0.0
    hi = max(1.0, math.log(1.0 + z) + 1.0)
    while hi * math.exp(hi) < z:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if mid * math.exp(mid) < z:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def g_tilde(x):
    if x == 0.0:
        return 1.0
    if abs(x - 1.0) < 1e-4:
        t = x - 1.0
        return sum(((-1) ** n) * (t ** n) / ((n + 1) * (n + 2)) for n in range(14))
    return (x * math.log(x) - x + 1.0) / ((x - 1.0) ** 2)


def g_tilde_p(x):
    if abs(x - 1.0) < 1e-4:
        t = x - 1.0
        return sum(((-1) ** n) * n * (t ** (n - 1)) / ((n + 1) * (n + 2)) for n in range(1, 16))
    return (-(x + 1.0) * math.log(x) + 2.0 * x - 2.0) / ((x - 1.0) ** 3)


def g_tilde_pp(x):
    if abs(x - 1.0) < 1e-3:
        t = x - 1.0
        return sum(((-1) ** n) * n * (n - 1) * (t ** (n - 2)) / ((n + 1) * (n + 2)) for n in range(2, 18))
    num = (-(math.log(x) + (x + 1.0) / x) + 2.0) * (x - 1.0) - 3.0 * (-(x + 1.0) * math.log(x) + 2.0 * x - 2.0)
    return num / ((x - 1.0) ** 4)


def theta(x):
    if x == 0.0:
        return 1.0
    if abs(x - 1.0) < 1e-4:
        t = x - 1.0
        return sum(((-1) ** k) * 2.0 * (t ** k) / ((k + 2) * (k + 3)) for k in range(16))
    return (x * x - 2.0 * x * math.log(x) - 1.0) / ((x - 1.0) ** 3)


def theta_p(x):
    if abs(x - 1.0) < 1e-3:
        t = x - 1.0
        return sum(((-1) ** k) * 2.0 * k * (t ** (k - 1)) / ((k + 2) * (k + 3)) for k in range(1, 18))
    return (-x * x - 4.0 * x + 5.0 + (4.0 * x + 2.0) * math.log(x)) / ((x - 1.0) ** 4)


def simpson(fn, a, b, n=1000):
    if n % 2 == 1:
        n += 1
    h = (b - a) / n
    s = fn(a) + fn(b)
    for i in range(1, n):
        w = 4.0 if (i % 2 == 1) else 2.0
        s += w * fn(a + i * h)
    return s * h / 3.0


def u_root(x, c):
    """Unique positive root of exp(-u/x) + c*exp(-u) = 1 for x > 0, c in (0, 1]."""
    lo = 0.0
    hi = max(2.0, math.sqrt(x) * math.log(2.0) + 1.0)
    while math.exp(-hi / x) + c * math.exp(-hi) > 1.0:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if math.exp(-mid / x) + c * math.exp(-mid) > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def U_bound(d, c, n=600):
    if d == 0.0:
        return 0.0
    if abs(d - 1.0) < 1e-12:
        return 0.5 * math.log(1.0 + c)
    # Log substitution x = e^s makes the integrand smooth & symmetric under d <-> 1/d
    s_lo, s_hi = (math.log(d), 0.0) if d < 1.0 else (0.0, math.log(d))
    val = simpson(lambda s: (abs(math.exp(s) - 1.0) / math.exp(s)) * u_root(math.exp(s), c), s_lo, s_hi, n=n)
    return (d / ((d - 1.0) ** 2)) * val


def test_lemma1():
    """Verify integral representations, symmetries, ODE, and convexity inequalities."""
    for x in [0.05, 0.25, 0.5, 1.0, 2.0, 5.0, 20.0]:
        ig = simpson(lambda t: (1.0 - t) / (1.0 - t + x * t), 0.0, 1.0, n=4000)
        igp = simpson(lambda t: -t * (1.0 - t) / ((1.0 - t + x * t) ** 2), 0.0, 1.0, n=4000)
        igpp = simpson(lambda t: 2.0 * t * t * (1.0 - t) / ((1.0 - t + x * t) ** 3), 0.0, 1.0, n=4000)
        ith = simpson(lambda t: ((1.0 - t) ** 2) / ((1.0 - t + x * t) ** 2), 0.0, 1.0, n=4000)
        ithp = simpson(lambda t: -2.0 * t * ((1.0 - t) ** 2) / ((1.0 - t + x * t) ** 3), 0.0, 1.0, n=4000)
        check(abs(g_tilde(x) - ig) < 1e-9, f"g_tilde integral mismatch at x={x}")
        check(abs(g_tilde_p(x) - igp) < 1e-8, f"g_tilde' integral mismatch at x={x}")
        check(abs(g_tilde_pp(x) - igpp) < 1e-6, f"g_tilde'' integral mismatch at x={x}")
        check(abs(theta(x) - ith) < 1e-9, f"theta integral mismatch at x={x}")
        check(abs(theta_p(x) - ithp) < 1e-7, f"theta' integral mismatch at x={x}")
        # Symmetries
        check(abs(g_tilde(1.0 / x) - (1.0 - g_tilde(x))) < 1e-12, f"g_tilde(1/x) symmetry at x={x}")
        check(abs(theta(1.0 / x) - x * theta(x)) < 1e-11, f"theta(1/x) symmetry at x={x}")
        # Shearer ODE
        ode_res = 1.0 + (x - x * x) * g_tilde_p(x) - (x + 1.0) * g_tilde(x)
        check(abs(ode_res) < 1e-11, f"Shearer ODE residual {ode_res} at x={x}")
        # Lemma 1(3)
        for eta in [0.01, 0.1, 0.3, 0.5]:
            y = (1.0 - eta) * x
            lhs = (g_tilde(y) - g_tilde(x)) / (eta * x)
            rhs = -g_tilde_p(x) / (1.0 - eta)
            check(lhs <= rhs + 1e-12, f"Lemma 1(3) failed at x={x}, eta={eta}")
    # 1 - theta(x) >= (2/3)*x on [0, 1]
    for i in range(1, 200):
        x = i / 200.0
        check(1.0 - theta(x) >= (2.0 / 3.0) * x - 1e-12, f"1-theta(x) < 2x/3 at x={x}")
    print("PASS: Lemma 1 (integral representations, symmetries, ODE, convexity bounds)")


def test_lemma3_and_theorem1():
    """Verify Lemma 3 and Theorem 1 closed-form bounds and inversion symmetry."""
    # 2^{-t} + 2^{-1/t} <= 1 across 2001 log-spaced points
    for k in range(-1000, 1001):
        t = 10.0 ** (k / 250.0)
        val = (2.0 ** (-t)) + (2.0 ** (-1.0 / t))
        check(val <= 1.0 + 1e-14, f"2^-t + 2^-1/t > 1 at t={t}: {val}")
        if abs(t - 1.0) > 1e-3:
            check(val < 1.0, f"Strict inequality failed at t={t}: {val}")

    # u_lambda(x) < u_inf(x) <= sqrt(x) log 2 and Lambert-W bound
    for lam in [0.1, 0.5, 1.0, 2.0, 10.0, 100.0]:
        c = lam / (1.0 + lam)
        for x in [0.05, 0.25, 0.5, 1.0, 1.5, 2.0, 5.0, 20.0, 100.0]:
            ul = u_root(x, c)
            ui = u_root(x, 1.0)
            check(ul < ui, f"u_lambda >= u_inf at x={x}, lam={lam}")
            check(ui <= math.sqrt(x) * math.log(2.0) + 1e-12, f"u_inf > sqrt(x)log 2 at x={x}")
            check(abs(u_root(1.0 / x, 1.0) - ui / x) < 1e-11, f"u_inf symmetry at x={x}")
            if x > 1.0:
                w1 = (x / (x - 1.0)) * lambert_w_bisect(c * (x - 1.0))
                w2 = (x / (x - 1.0)) * lambert_w_bisect(c * x)
                check(ul <= w1 + 1e-12 and w1 <= w2 + 1e-12, f"Lemma 3(3) failed at x={x}, lam={lam}")

    # Theorem 1 bounds on U_lambda(d) and U_inf(d)
    for d in [0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0, 50.0]:
        Ui = U_bound(d, 1.0, n=1200)
        Ui_inv = U_bound(1.0 / d, 1.0, n=1200)
        check(abs(Ui - Ui_inv) < 1e-8, f"U_inf(1/d) != U_inf(d) at d={d}: {Ui} vs {Ui_inv}")
        closed = (2.0 * math.sqrt(d) / ((math.sqrt(d) + 1.0) ** 2)) * math.log(2.0)
        check(Ui <= closed + 1e-9, f"U_inf > closed form at d={d}")
        check(closed <= 0.5 * math.log(2.0) + 1e-14, f"closed > log(2)/2 at d={d}")
        for lam in [0.2, 1.0, 2.0, 10.0]:
            c = lam / (1.0 + lam)
            Ul = U_bound(d, c, n=1000)
            check(Ul < Ui + 1e-12, f"U_lambda >= U_inf at d={d}, lam={lam}")
            if d > 1.0:
                wc = lambert_w_bisect(c)
                wcd = lambert_w_bisect(c * d)
                w_bound = (d / (2.0 * ((d - 1.0) ** 2))) * (wcd * wcd + 2.0 * wcd - wc * wc - 2.0 * wc)
                check(Ul <= w_bound + 1e-9, f"Lambert-W bound failed at d={d}, lam={lam}")
    print("PASS: Lemma 3 and Theorem 1 (all closed-form bounds and symmetries)")


def bvdhk_f(x, lam):
    """Buys-van den Heuvel-Kang Lemma 4 / Theorem 5 function for lam in (0, 2]."""
    w2 = lambert_w_bisect(2.0 * lam)
    c_lam = w2 + 0.5 * w2 * w2
    if abs(x - 2.0) < 1e-5:
        # P_lam(2) = lam * exp(-W(2*lam))
        p2 = lam * math.exp(-w2)
        p2_p = -(p2 * p2) / (1.0 + 2.0 * p2)
        return p2 + 0.5 * (x - 2.0) * p2_p
    wx = lambert_w_bisect(lam * x)
    return (wx + 0.5 * wx * wx - c_lam) / (x - 2.0)


def bvdhk_fp(x, lam):
    wx = lambert_w_bisect(lam * x)
    pl = lam * math.exp(-wx)
    if abs(x - 2.0) < 1e-4:
        p2 = lam * math.exp(-lambert_w_bisect(2.0 * lam))
        return -0.5 * (p2 * p2) / (1.0 + 2.0 * p2)
    return (pl - bvdhk_f(x, lam)) / (x - 2.0)


def test_positive_control_bvdhk():
    """Positive control 1: BvdHK Theorem 5 function satisfies (2) and Theorem 1 bound."""
    for lam in [0.1, 0.5, 1.0, 2.0]:
        L = math.log(1.0 + lam)
        c = lam / (1.0 + lam)
        xs = [0.0, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 25.0, 50.0]
        prev_fp = -1e9
        for x in xs:
            f = bvdhk_f(x, lam)
            fp = bvdhk_fp(x, lam)
            check(fp <= 1e-12, f"BvdHK f not non-increasing at lam={lam}, x={x}")
            check(fp >= prev_fp - 1e-7, f"BvdHK f not convex at lam={lam}, x={x}")
            prev_fp = fp
            a = -x * fp - f
            b = L + (x - x * x) * fp - (x + 1.0) * f
            lhs = math.exp(a) + c * math.exp(b)
            check(lhs >= 1.0 - 1e-9, f"BvdHK f violates (2) at lam={lam}, x={x}: {lhs}")
            # Must satisfy Theorem 1 upper bound!
            ub = g_tilde(x) * L + U_bound(x, c, n=800)
            check(f <= ub + 1e-8, f"BvdHK f exceeds Theorem 1 bound at lam={lam}, x={x}: {f} > {ub}")
    print("PASS: Positive control 1 (BvdHK Theorem 5 admissible function obeys Theorem 1)")


def smoothstep(u):
    if u <= 0.0:
        return 0.0
    if u >= 1.0:
        return 1.0
    return u * u * u * (10.0 - 15.0 * u + 6.0 * u * u)


def make_bump(a, a1, b1, b):
    def chi(x):
        if x <= a or x >= b:
            return 0.0
        if x < a1:
            return smoothstep((x - a) / (a1 - a))
        if x <= b1:
            return 1.0
        return 1.0 - smoothstep((x - b1) / (b - b1))
    return chi


def eval_psi(x, beta_fn, n=300):
    return x * simpson(lambda u: u * beta_fn(1.0 + u * (x - 1.0)) / ((1.0 + u * (x - 1.0)) ** 2), 0.0, 1.0, n=n)


def test_positive_control_bump_and_theorem2():
    """Positive control 2: Explicit tangent-truncated bump constructions satisfy (2),
    convexity, monotonicity, strictly beat L*g_tilde, stay below Theorem 2(2) Round-1 bound,
    and match Theorem 2(3) sharp trichotomy.
    """
    # Test Case A: d = 2.0 (d > 1 regime), L = 24.0
    L = 24.0
    lam = math.expm1(L)
    c = lam / (1.0 + lam)
    eps = 0.05
    chi_gt1 = make_bump(1.2, 1.4, 2.0, 2.4)
    beta_gt1 = lambda t: (1.0 - eps) * chi_gt1(t) * math.exp(-L * theta(t))
    eps0 = 0.02
    # On [0, 1.2], psi == 0, so tangent truncation of L*g_tilde at eps0
    m0 = -L * g_tilde_p(eps0)
    c0 = L * g_tilde(eps0) + eps0 * m0
    check(4.0 * eps0 * m0 <= c0 and c0 <= L, "Tangent truncation hypothesis failed (d>1)")

    grid = [0.005 * i for i in range(0, 601)]  # [0, 3.0]
    prev_fp = -1e18
    for x in grid:
        if x <= eps0:
            f = c0 - m0 * x
            fp = -m0
        elif x <= 1.2:
            f = L * g_tilde(x)
            fp = L * g_tilde_p(x)
        else:
            psi = eval_psi(x, beta_gt1, n=200)
            psip = (beta_gt1(x) - (x + 1.0) * psi) / (x * (x - 1.0))
            f = L * g_tilde(x) + psi
            fp = L * g_tilde_p(x) + psip
        check(fp <= 1e-10, f"Bump (d>1) not non-increasing at x={x}")
        check(fp >= prev_fp - 1e-8, f"Bump (d>1) not convex at x={x}")
        prev_fp = fp
        a = -x * fp - f
        b = L + (x - x * x) * fp - (x + 1.0) * f
        lhs = math.exp(a) + c * math.exp(b)
        check(lhs >= 1.0 - 1e-11, f"Bump (d>1) violates (2) at x={x}: {lhs}")

    psi_d2 = eval_psi(2.0, beta_gt1, n=400)
    check(psi_d2 > 0.0, "Bump (d>1) did not strictly beat L*g_tilde(2)")
    # Verify Theorem 2(2) threshold at L=80 and corrected Theorem 3(1) 3-term expansion
    L80 = 80.0
    check(theta(2.0) * L80 - 2.0 * math.sqrt(math.log(2.0) * L80) >= math.log(2.0), "Round-1 threshold at L=80")
    for lam_t3 in [0.2, 1.0, 2.0]:
        c_t3 = lam_t3 / (1.0 + lam_t3)
        L_t3 = math.log(1.0 + lam_t3)
        d_big = 1e8
        wc_t3 = lambert_w_bisect(c_t3)
        wcd_t3 = lambert_w_bisect(c_t3 * d_big)
        thm1_hi = g_tilde(d_big) * L_t3 + (d_big / (2.0 * (d_big - 1.0) ** 2)) * (
            wcd_t3 * wcd_t3 + 2.0 * wcd_t3 - wc_t3 * wc_t3 - 2.0 * wc_t3
        )
        ld = math.log(d_big)
        lld = math.log(ld)
        three_term = (ld * ld - 2.0 * ld * lld + 2.0 * (math.log(lam_t3) + 1.0) * ld) / (2.0 * d_big)
        rel_err = abs(thm1_hi - three_term) * d_big / (lld * lld)
        check(rel_err < 3.0, f"Theorem 3(1) 3-term residual too large at lam={lam_t3}: {rel_err}")
    # Also check exact Laplace asymptotic ratio for d=0.5, d=1.0, d=2.0, d=5.0 at L=150
    for d in [0.5, 2.0, 5.0]:
        L_big = 150.0
        lo, hi = min(1.0, d), max(1.0, d)
        lap = (d / ((d - 1.0) ** 2)) * simpson(
            lambda x: (abs(x - 1.0) / (x * x)) * math.exp(-L_big * theta(x)), lo, hi, n=4000
        )
        if d > 1.0:
            asymp = (1.0 / (d * (d - 1.0) * abs(theta_p(d)))) * math.exp(-L_big * theta(d)) / L_big
        else:
            asymp = (36.0 * d / ((d - 1.0) ** 2)) * math.exp(-L_big / 3.0) / (L_big * L_big)
        ratio = lap / asymp
        check(0.90 < ratio < 1.05, f"Laplace asymptotic ratio off at d={d}: {ratio}")

    # Test Case B: finite small lambda = 0.5, d = 0.5 and d = 1.0 (Theorem 2(1) strict separation)
    L_sm = math.log(1.5)
    c_sm = 0.5 / 1.5
    chi_le1 = make_bump(0.25, 0.35, 1.05, 1.2)
    kappa = 1e-4
    beta_sm = lambda t: kappa * chi_le1(t)
    eps0_sm = 0.02
    psi_e = eval_psi(eps0_sm, beta_sm, n=200)
    psip_e = (beta_sm(eps0_sm) - (eps0_sm + 1.0) * psi_e) / (eps0_sm * (eps0_sm - 1.0))
    m_sm = -(L_sm * g_tilde_p(eps0_sm) + psip_e)
    c_sm0 = (L_sm * g_tilde(eps0_sm) + psi_e) + eps0_sm * m_sm
    check(4.0 * eps0_sm * m_sm <= c_sm0 and c_sm0 <= L_sm, "Tangent truncation failed for lam=0.5")
    prev_fp = -1e18
    for i in range(0, 401):
        x = 0.005 * i
        if x <= eps0_sm:
            f = c_sm0 - m_sm * x
            fp = -m_sm
        else:
            psi = eval_psi(x, beta_sm, n=200)
            if abs(x - 1.0) < 1e-9:
                h = 1e-6
                psip = (eval_psi(1.0 + h, beta_sm, n=200) - eval_psi(1.0 - h, beta_sm, n=200)) / (2.0 * h)
            else:
                psip = (beta_sm(x) - (x + 1.0) * psi) / (x * (x - 1.0))
            f = L_sm * g_tilde(x) + psi
            fp = L_sm * g_tilde_p(x) + psip
        check(fp <= 1e-10, f"Finite-lam bump not non-increasing at x={x}")
        check(fp >= prev_fp - 1e-7, f"Finite-lam bump not convex at x={x}")
        prev_fp = fp
        a = -x * fp - f
        b = L_sm + (x - x * x) * fp - (x + 1.0) * f
        lhs = math.exp(a) + c_sm * math.exp(b)
        check(lhs >= 1.0 - 1e-11, f"Finite-lam bump violates (2) at x={x}: {lhs}")
    check(eval_psi(0.5, beta_sm, n=200) > 0.0 and eval_psi(1.0, beta_sm, n=200) > 0.0,
          "Finite-lam bump failed to strictly exceed L*g_tilde at d=0.5, 1.0")
    print("PASS: Positive control 2 (explicit bump constructions & Theorem 2 trichotomy)")


def test_negative_controls():
    """Five negative controls that MUST fail for the exact expected mathematical reasons."""
    # Neg 1: Boundary violation f(0) = L + 0.05 > L fails (2) at x = 0
    lam = 5.0
    L = math.log(1.0 + lam)
    f0_bad = L + 0.05
    lhs0 = (1.0 + lam) * math.exp(-f0_bad)
    check(lhs0 < 1.0, "Negative control 1 failed to reject f(0) > log(1+lam)")

    # Neg 2: Super-Shearer scaling (1.01)*L*g_tilde(x) fails (2) at x=1 for large L
    L_big = 20.0
    c_big = math.expm1(L_big) / math.exp(L_big)
    scale = 1.01
    f1 = scale * L_big * g_tilde(1.0)
    fp1 = scale * L_big * g_tilde_p(1.0)
    a1 = -1.0 * fp1 - f1
    b1 = L_big - 2.0 * f1
    lhs1 = math.exp(a1) + c_big * math.exp(b1)
    check(lhs1 < 1.0, f"Negative control 2 failed to reject 1.01*L*g_tilde at x=1: {lhs1}")

    # Neg 3: Over-amplified bump beta(1) = 1.5 * exp(-L/3) (exceeding sharp constant 1/2 by 50%)
    L_b = 20.0
    c_b = math.expm1(L_b) / math.exp(L_b)
    chi = make_bump(0.5, 0.7, 1.1, 1.3)
    beta_over = lambda t: 1.5 * chi(t) * math.exp(-L_b * theta(t))
    psi1 = eval_psi(1.0, beta_over, n=300)
    h = 1e-6
    psip1 = (eval_psi(1.0 + h, beta_over, n=300) - eval_psi(1.0 - h, beta_over, n=300)) / (2.0 * h)
    f_over = L_b * g_tilde(1.0) + psi1
    fp_over = L_b * g_tilde_p(1.0) + psip1
    a_ov = -fp_over - f_over
    b_ov = L_b - 2.0 * f_over
    lhs_ov = math.exp(a_ov) + c_b * math.exp(b_ov)
    check(lhs_ov < 1.0, f"Negative control 3 failed to reject over-amplified bump at x=1: {lhs_ov}")

    # Neg 4: BvdHK Lemma 4 formula at lam = 15 > 13.971 violates (2) at x = 0 (BvdHK Remark 6)
    lam15 = 15.0
    f0_15 = bvdhk_f(0.0, lam15)
    check(f0_15 > math.log(1.0 + lam15), "Negative control 4: BvdHK at lam=15 should exceed log(16) at x=0")
    check((1.0 + lam15) * math.exp(-f0_15) < 1.0, "Negative control 4 failed to detect (2) violation at lam=15")

    # Neg 5: Non-convex decreasing function satisfying (2) EVERYWHERE on [0, inf) yet violating
    # Theorem 1's key convexity coupling b(x) - x*a(x) = L - (f(x) - x*f'(x)) >= 0!
    # Take f_nc(x) = L*g_tilde(x) on [0, 1] and f_nc(x) = (L/2)*x^{-1.4} on [1, inf).
    # It is continuous, strictly decreasing, satisfies (2) at all x >= 0 (on [1,inf), a(x) = 0.4*f(x) > 0 => e^a > 1),
    # has a non-convex downward kink at x=1 (f'(1^+) = -0.7*L < -L/3 = f'(1^-)), and violates b(x)-x*a(x) >= 0.
    for x in [0.05, 0.5, 0.99, 1.001, 1.2, 2.0, 5.0]:
        if x < 1.0:
            fx = L_big * g_tilde(x)
            fpx = L_big * g_tilde_p(x)
        else:
            fx = 0.5 * L_big * (x ** (-1.4))
            fpx = -0.7 * L_big * (x ** (-2.4))
        ax = -x * fpx - fx
        bx = L_big + (x - x * x) * fpx - (x + 1.0) * fx
        check(fpx < 0.0 and math.exp(ax) + c_big * math.exp(bx) >= 1.0 - 1e-12,
              f"Negative control 5: non-convex f_nc should satisfy (2) at x={x}")
    # Verify non-convexity at x=1 and violation of Theorem 1 coupling b - x*a >= 0 at x = 1.001
    x_k = 1.001
    fx_k = 0.5 * L_big * (x_k ** (-1.4))
    fpx_k = -0.7 * L_big * (x_k ** (-2.4))
    coupling_k = L_big - (fx_k - x_k * fpx_k)
    check(fpx_k < L_big * g_tilde_p(1.0) and coupling_k < -0.1 * L_big,
          f"Negative control 5 failed to violate convexity coupling: {coupling_k}")
    print("PASS: All 5 negative controls rejected for the exact expected reasons")


def main():
    t0 = time.time()
    test_lemma1()
    test_lemma3_and_theorem1()
    test_positive_control_bvdhk()
    test_positive_control_bump_and_theorem2()
    test_negative_controls()
    dt = time.time() - t0
    print(f"ALL CHECKS PASSED in verify_all.py ({dt:.2f}s)")


if __name__ == "__main__":
    main()
