#!/usr/bin/env python3
"""Independent verifier (Method 2: 55-digit decimal.Decimal arithmetic,
composite 8-point Gauss-Legendre quadrature, Newton iteration) for the
resolution of Buys-van den Heuvel-Kang Remark 8 (Erdos Problem #165).

Pure Python 3 stdlib only. Contains zero assert statements.
"""
from decimal import Decimal, getcontext
import sys
import time

getcontext().prec = 55

D0 = Decimal(0)
D1 = Decimal(1)
D2 = Decimal(2)
D3 = Decimal(3)
D4 = Decimal(4)
D5 = Decimal(5)
D6 = Decimal(6)
D7 = Decimal(7)
LN2 = D2.ln()


def check(cond, msg):
    if not cond:
        print(f"FAIL: {msg}", file=sys.stderr)
        raise SystemExit(1)


# Exact 8-point Gauss-Legendre nodes and weights on [-1, 1] computed to 55 digits via Newton on P_8(x)
def build_gl8():
    # P_8(x) = (6435 x^8 - 12012 x^6 + 6930 x^4 - 1260 x^2 + 35) / 128
    def p8_and_dp8(x):
        x2 = x * x
        p = (((Decimal(6435) * x2 - Decimal(12012)) * x2 + Decimal(6930)) * x2 - Decimal(1260)) * x2 + Decimal(35)
        dp = (((Decimal(51480) * x2 - Decimal(72072)) * x2 + Decimal(27720)) * x2 - Decimal(2520)) * x
        return p / Decimal(128), dp / Decimal(128)

    # Initial guesses for the 4 positive roots of P_8(x)
    pos_guesses = [Decimal("0.1834"), Decimal("0.5255"), Decimal("0.7967"), Decimal("0.9603")]
    pairs = []
    for g in pos_guesses:
        x = g
        for _ in range(15):
            p, dp = p8_and_dp8(x)
            step = p / dp
            x -= step
            if abs(step) < Decimal("1e-52"):
                break
        _, dp = p8_and_dp8(x)
        w = D2 / ((D1 - x * x) * dp * dp)
        pairs.append((-x, w))
        pairs.append((x, w))
    pairs.sort(key=lambda t: t[0])
    return pairs


GL8 = build_gl8()


def gl_integrate(fn, a, b, panels=40):
    h = (b - a) / Decimal(panels)
    half_h = h / D2
    total = D0
    for i in range(panels):
        mid = a + (Decimal(i) + Decimal("0.5")) * h
        for node, weight in GL8:
            total += weight * fn(mid + half_h * node)
    return total * half_h


def lambert_w_newton(z):
    """Principal branch Lambert W(z) via Newton iteration to 50 digits."""
    if z == D0:
        return D0
    w = (D1 + z).ln() if z > D1 else z
    if w < Decimal("0.1") and z > D0:
        w = z / (D1 + z)
    for _ in range(30):
        ew = w.exp()
        f = w * ew - z
        fp = ew * (w + D1)
        step = f / fp
        w -= step
        if abs(step) < Decimal("1e-48"):
            break
    return w


def u_root_newton(x, c):
    """Unique positive root of exp(-u/x) + c*exp(-u) = 1 via Newton iteration."""
    u = x.sqrt() * LN2 if x > Decimal("0.1") else x * (D1 + c).ln()
    inv_x = D1 / x
    for _ in range(40):
        e1 = (-u * inv_x).exp()
        e2 = (-u).exp()
        f = e1 + c * e2 - D1
        fp = -inv_x * e1 - c * e2
        step = f / fp
        u -= step
        if abs(step) < Decimal("1e-48"):
            break
    return u


def dec_pow_int(base, exp):
    if exp == 0:
        return D1
    return base ** exp


def g_tilde_dec(x):
    if x == D0:
        return D1
    if x == D1:
        return D1 / D2
    if abs(x - D1) < Decimal("1e-6"):
        t = x - D1
        return sum(((-D1) ** n) * dec_pow_int(t, n) / Decimal((n + 1) * (n + 2)) for n in range(18))
    return (x * x.ln() - x + D1) / ((x - D1) ** 2)


def g_tilde_p_dec(x):
    if x == D1:
        return -D1 / D6
    if abs(x - D1) < Decimal("1e-6"):
        t = x - D1
        return sum(((-D1) ** n) * Decimal(n) * dec_pow_int(t, n - 1) / Decimal((n + 1) * (n + 2)) for n in range(1, 20))
    return (-(x + D1) * x.ln() + D2 * x - D2) / ((x - D1) ** 3)


def theta_dec(x):
    if x == D0:
        return D1
    if x == D1:
        return D1 / D3
    if abs(x - D1) < Decimal("1e-6"):
        t = x - D1
        return sum(((-D1) ** k) * D2 * dec_pow_int(t, k) / Decimal((k + 2) * (k + 3)) for k in range(20))
    return (x * x - D2 * x * x.ln() - D1) / ((x - D1) ** 3)


def theta_p_dec(x):
    if x == D1:
        return -D1 / D6
    if abs(x - D1) < Decimal("1e-6"):
        t = x - D1
        return sum(((-D1) ** k) * D2 * Decimal(k) * dec_pow_int(t, k - 1) / Decimal((k + 2) * (k + 3)) for k in range(1, 20))
    return (-x * x - D4 * x + D5 + (D4 * x + D2) * x.ln()) / ((x - D1) ** 4)


def U_dec_log(d, c, panels=30):
    s_lo, s_hi = (d.ln(), D0) if d < D1 else (D0, d.ln())
    val = gl_integrate(lambda s: (abs(s.exp() - D1) / s.exp()) * u_root_newton(s.exp(), c), s_lo, s_hi, panels=panels)
    return (d / ((d - D1) ** 2)) * val


def verify_high_precision_identities():
    """Verify Lemma 1, Lemma 3, and Theorem 1 identities to > 25 digits."""
    for xs in ["0.2", "0.5", "1", "2", "5"]:
        x = Decimal(xs)
        ig = gl_integrate(lambda t: (D1 - t) / (D1 - t + x * t), D0, D1, panels=50)
        ith = gl_integrate(lambda t: ((D1 - t) ** 2) / ((D1 - t + x * t) ** 2), D0, D1, panels=50)
        check(abs(g_tilde_dec(x) - ig) < Decimal("1e-25"), f"High-prec g_tilde integral at x={x}")
        check(abs(theta_dec(x) - ith) < Decimal("1e-25"), f"High-prec theta integral at x={x}")
        check(abs(g_tilde_dec(D1 / x) - (D1 - g_tilde_dec(x))) < Decimal("1e-45"), f"g_tilde symmetry at x={x}")
        check(abs(theta_dec(D1 / x) - x * theta_dec(x)) < Decimal("1e-45"), f"theta symmetry at x={x}")

    # Verify 2^-t + 2^-1/t <= 1 and Theorem 1 integral bounds to high precision
    for ds in ["0.25", "0.5", "2", "4", "10"]:
        d = Decimal(ds)
        t = d.sqrt()
        h = (-t * LN2).exp() + (-(D1 / t) * LN2).exp()
        check(h < D1, f"2^-t + 2^-1/t not strictly < 1 at t={t}")
        Ui = U_dec_log(d, D1, panels=30)
        Ui_inv = U_dec_log(D1 / d, D1, panels=30)
        check(abs(Ui - Ui_inv) < Decimal("1e-25"), f"High-prec U_inf symmetry at d={d}")
        closed = (D2 * d.sqrt() / ((d.sqrt() + D1) ** 2)) * LN2
        check(Ui < closed and closed < LN2 / D2, f"High-prec Theorem 1(1) bound at d={d}")
        if d > D1:
            for lams in ["0.5", "1", "5", "50"]:
                lam = Decimal(lams)
                c = lam / (D1 + lam)
                Ul = U_dec_log(d, c, panels=30)
                wc = lambert_w_newton(c)
                wcd = lambert_w_newton(c * d)
                wub = (d / (D2 * (d - D1) ** 2)) * (wcd * wcd + D2 * wcd - wc * wc - D2 * wc)
                check(Ul < Ui and Ul < wub, f"High-prec Theorem 1(2) bound at d={d}, lam={lam}")
    print("PASS: High-precision (50-digit) Lemma 1, Lemma 3, Theorem 1 identities and bounds")


def smoothstep_dec(u):
    if u <= D0:
        return D0
    if u >= D1:
        return D1
    return u * u * u * (Decimal(10) - Decimal(15) * u + D6 * u * u)


def make_bump_dec(a, a1, b1, b):
    def chi(x):
        if x <= a or x >= b:
            return D0
        if x < a1:
            return smoothstep_dec((x - a) / (a1 - a))
        if x <= b1:
            return D1
        return D1 - smoothstep_dec((x - b1) / (b - b1))
    return chi


def eval_psi_dec(x, beta_fn, panels=24):
    return x * gl_integrate(
        lambda u: u * beta_fn(D1 + u * (x - D1)) / ((D1 + u * (x - D1)) ** 2), D0, D1, panels=panels
    )


def verify_strict_large_L_bumps():
    """Positive control: strict LHS > 1 at L = 20, 30, 40 in 50-digit precision
    (eliminating float64 cancellation) for both d <= 1 and d > 1 bump families.
    """
    eps = Decimal("0.05")
    eps0 = Decimal("0.02")
    # Family 1: d in (0, 1], support on [0.25, 1.2], flat on [0.4, 1.05]
    chi1 = make_bump_dec(Decimal("0.25"), Decimal("0.4"), Decimal("1.05"), Decimal("1.2"))
    for L_int in [20, 30, 40]:
        L = Decimal(L_int)
        c = D1 - (-L).exp()
        beta = lambda t, L=L: (D1 - eps) * chi1(t) * (-L * theta_dec(t)).exp()
        psi_e = eval_psi_dec(eps0, beta, panels=20)
        psip_e = (beta(eps0) - (eps0 + D1) * psi_e) / (eps0 * (eps0 - D1))
        m0 = -(L * g_tilde_p_dec(eps0) + psip_e)
        c0 = (L * g_tilde_dec(eps0) + psi_e) + eps0 * m0
        check(D4 * eps0 * m0 <= c0 and c0 <= L, f"Tangent truncation failed at L={L_int}")

        # Sample across all subregions: [0, eps0], (eps0, 0.25], [0.25, 1.2], (1.2, 2.5]
        pts = [
            Decimal("0"), Decimal("0.01"), Decimal("0.02"), Decimal("0.05"),
            Decimal("0.15"), Decimal("0.25"), Decimal("0.4"), Decimal("0.5"),
            Decimal("0.8"), Decimal("1.0"), Decimal("1.05"), Decimal("1.15"),
            Decimal("1.2"), Decimal("1.5"), Decimal("2.5"),
        ]
        prev_fp = Decimal("-1e30")
        for x in pts:
            if x <= eps0:
                f = c0 - m0 * x
                fp = -m0
            else:
                psi = eval_psi_dec(x, beta, panels=24)
                if x == D1:
                    h = Decimal("1e-12")
                    psip = (eval_psi_dec(D1 + h, beta, panels=24) - eval_psi_dec(D1 - h, beta, panels=24)) / (D2 * h)
                else:
                    psip = (beta(x) - (x + D1) * psi) / (x * (x - D1))
                f = L * g_tilde_dec(x) + psi
                fp = L * g_tilde_p_dec(x) + psip
            check(fp < D0, f"50-digit bump not strictly decreasing at L={L_int}, x={x}")
            check(fp >= prev_fp - Decimal("1e-25"), f"50-digit bump not convex at L={L_int}, x={x}")
            prev_fp = fp
            a = -x * fp - f
            b = L + (x - x * x) * fp - (x + D1) * f
            lhs = a.exp() + c * b.exp()
            # Strictly > 1 at every point!
            check(lhs > D1, f"50-digit bump failed strict LHS > 1 at L={L_int}, x={x}: lhs-1={lhs - D1}")

        # Verify exact value at d=1 equals (1-eps)/2 * exp(-L/3)
        psi1 = eval_psi_dec(D1, beta, panels=24)
        exact1 = ((D1 - eps) / D2) * (-L / D3).exp()
        check(abs(psi1 - exact1) < exact1 * Decimal("1e-20"), f"Exact d=1 value mismatch at L={L_int}")

    # Family 2: d = 2.0 (d > 1), L = 30
    L = Decimal(30)
    c = D1 - (-L).exp()
    chi2 = make_bump_dec(Decimal("1.2"), Decimal("1.4"), Decimal("2.0"), Decimal("2.4"))
    beta2 = lambda t: (D1 - eps) * chi2(t) * (-L * theta_dec(t)).exp()
    for x in [Decimal("1.2"), Decimal("1.5"), Decimal("1.8"), Decimal("2.0"), Decimal("2.2"), Decimal("2.5"), Decimal("4.0")]:
        psi = eval_psi_dec(x, beta2, panels=24)
        psip = (beta2(x) - (x + D1) * psi) / (x * (x - D1))
        f = L * g_tilde_dec(x) + psi
        fp = L * g_tilde_p_dec(x) + psip
        a = -x * fp - f
        b = L + (x - x * x) * fp - (x + D1) * f
        lhs = a.exp() + c * b.exp()
        check(lhs > D1 and fp < D0, f"50-digit d>1 bump failed at x={x}")
    print("PASS: 50-digit strict bump verification (L=20, 30, 40; zero float64 cancellation)")


def verify_theorem3_joint_regimes():
    """Verify Theorem 3 sub-unit matching, polynomial-fugacity barrier, and Ramsey regime."""
    # 1. Sub-unit fugacity lambda = d^{-beta}, beta = 1/3: Theorem 5 lower vs Theorem 1 upper
    beta_exp = D1 / D3
    prev_gap = Decimal("10")
    for p in [6, 9, 12]:
        d = Decimal(10) ** p
        lam = (-(beta_exp * d.ln())).exp()
        c = lam / (D1 + lam)
        L = (D1 + lam).ln()
        scale = (d.ln() ** 2) / d
        # Theorem 5 lower bound
        wld = lambert_w_newton(lam * d)
        w2l = lambert_w_newton(D2 * lam)
        lb = (wld * wld + D2 * wld - w2l * w2l - D2 * w2l) / (D2 * (d - D2))
        # Theorem 1 closed-form upper bound
        wc = lambert_w_newton(c)
        wcd = lambert_w_newton(c * d)
        ub = g_tilde_dec(d) * L + (d / (D2 * (d - D1) ** 2)) * (wcd * wcd + D2 * wcd - wc * wc - D2 * wc)
        target = ((D1 - beta_exp) ** 2) / D2  # 2/9
        check(lb < ub, f"Theorem 5 lb >= Theorem 1 ub at d=10^{p}")
        gap = abs(ub / scale - target)
        check(gap < prev_gap, f"Sub-unit upper bound not converging to (1-beta)^2/2 at d=10^{p}")
        prev_gap = gap

    # 2. Polynomial fugacity lambda = d^alpha (alpha = 1): barrier below Proposition 9
    d = Decimal(10) ** 12
    lam = d
    c = lam / (D1 + lam)
    L = (D1 + lam).ln()
    scale = (d.ln() ** 2) / d
    wc = lambert_w_newton(c)
    wcd = lambert_w_newton(c * d)
    ub = g_tilde_dec(d) * L + (d / (D2 * (d - D1) ** 2)) * (wcd * wcd + D2 * wcd - wc * wc - D2 * wc)
    wld = lambert_w_newton(lam * d)
    phi_prop9 = (wld * wld + D2 * wld) / (D2 * d)
    ratio_ub = ub / scale
    ratio_prop9 = phi_prop9 / scale
    # ratio_ub -> 1.5, ratio_prop9 -> 2.0, gap -> 0.5
    check(ratio_ub < Decimal("1.55") and ratio_prop9 > Decimal("1.75"),
          f"Polynomial-fugacity barrier check failed: ub={ratio_ub}, prop9={ratio_prop9}")
    check(ratio_prop9 - ratio_ub > Decimal("0.30"), "Barrier separation below expected alpha^2/2 = 0.5 trend")

    # 3. Ramsey/Shearer regime: d = 10^6, log(1+lam) = (log d)^2
    d_r = Decimal(10) ** 6
    L_r = d_r.ln() ** 2
    lam_r = L_r.exp() - D1
    c_r = lam_r / (D1 + lam_r)
    wc_r = lambert_w_newton(c_r)
    wcd_r = lambert_w_newton(c_r * d_r)
    ub_r = g_tilde_dec(d_r) + (d_r / (D2 * (d_r - D1) ** 2)) * (wcd_r * wcd_r + D2 * wcd_r - wc_r * wc_r - D2 * wc_r) / L_r
    rel_err = (ub_r - g_tilde_dec(d_r)) / g_tilde_dec(d_r)
    check(rel_err < Decimal("0.05"), f"Ramsey regime relative excess too large: {rel_err}")
    print("PASS: Theorem 3 (joint (lambda, d) sub-unit matching, polynomial barrier, Ramsey regime)")


def verify_independent_negative_controls():
    """Independent 50-digit negative controls."""
    # Neg A: Replacing 1/2 by 0.51 in the sharp constant at d = 1 fails (2) at L = 30
    L = Decimal(30)
    c = D1 - (-L).exp()
    chi = make_bump_dec(Decimal("0.4"), Decimal("0.6"), Decimal("1.05"), Decimal("1.2"))
    # beta(1) = 1.02 * exp(-L/3) => psi(1) = 0.51 * exp(-L/3)
    beta_bad = lambda t: Decimal("1.02") * chi(t) * (-L * theta_dec(t)).exp()
    psi1 = eval_psi_dec(D1, beta_bad, panels=24)
    h = Decimal("1e-12")
    psip1 = (eval_psi_dec(D1 + h, beta_bad, panels=24) - eval_psi_dec(D1 - h, beta_bad, panels=24)) / (D2 * h)
    f1 = L * g_tilde_dec(D1) + psi1
    fp1 = L * g_tilde_p_dec(D1) + psip1
    lhs1 = (-fp1 - f1).exp() + c * (L - D2 * f1).exp()
    check(lhs1 < D1, f"Independent negative control A failed to reject 0.51*exp(-L/3) at d=1: {lhs1}")

    # Neg B: Testing u_root with wrong sign/coefficient (c = 1.1 > 1) exceeds sqrt(x)*log(2) at x = 1
    u_bad = u_root_newton(D1, Decimal("1.1"))
    check(u_bad > LN2, "Independent negative control B: c=1.1 root should exceed log(2)")
    print("PASS: Independent 50-digit negative controls rejected cleanly")


def main():
    t0 = time.time()
    verify_high_precision_identities()
    verify_strict_large_L_bumps()
    verify_theorem3_joint_regimes()
    verify_independent_negative_controls()
    dt = time.time() - t0
    print(f"ALL CHECKS PASSED in verify_independent.py ({dt:.2f}s)")


if __name__ == "__main__":
    main()
