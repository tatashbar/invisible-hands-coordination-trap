"""Recomputation of the numbers of the lower-tail (Weibull) sections of the paper.

Written independently of make_weibull.py, which drew the figure (it is neither run nor imported here). Uses only the formulas displayed in the paper:
  beta = 1 + 1/alpha,  mu_V = beta * Gamma(1 + 1/alpha),
  frontier  R_alpha(kappa, b) = inf_{h>0} E[(1 + D/h)_+],  D = Z - b - beta * kappa^(-1/alpha) * W,  P(W > w) = exp(-w^alpha),
  clause frontier p_alpha(m) = 1 - exp(-w*^alpha),  m (1 - exp(-w*^alpha)) = beta E[W 1{W <= w*}],
  inverse frontier m_alpha(p) = (beta/p) int_0^p (-ln(1-v))^(1/alpha) dv,  k_c(alpha)/((B-1)/2) = sup_p p/m_alpha(p).
"""
import math
from mpmath import mp, mpf, quad, gamma, exp, log, sqrt, pi, erfc, findroot, inf

mp.dps = 25


def Phi(x):
    return erfc(-x / sqrt(2)) / 2


def phi(x):
    return exp(-x * x / 2) / sqrt(2 * pi)


def G(x):
    """E (Z + x)_+ for standard normal Z."""
    return phi(x) + x * Phi(x)


def frontier(alpha, kappa, b=0):
    alpha = mpf(alpha)
    beta = 1 + 1 / alpha
    c = beta * mpf(kappa) ** (-1 / alpha)

    def val(h):
        # E[(h + Z - b - c W)_+] / h, W = E^(1/alpha), E standard exponential; substitute W = w
        f = lambda e: exp(-e) * G(h - b - c * e ** (1 / alpha))
        pts = [0, 1, 5, 20, 60]
        return quad(f, pts) / h

    # golden-section search on log h
    lo, hi = mpf(-4), mpf(5)
    g = (sqrt(5) - 1) / 2
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1, f2 = val(exp(x1)), val(exp(x2))
    for _ in range(70):
        if f1 < f2:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - g * (hi - lo)
            f1 = val(exp(x1))
        else:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + g * (hi - lo)
            f2 = val(exp(x2))
    return min(min(f1, f2), mpf(1))


def trunc_mean(alpha, w):
    """E[W 1{W <= w}]."""
    alpha = mpf(alpha)
    return quad(lambda x: x * alpha * x ** (alpha - 1) * exp(-x ** alpha), [0, w])


def p_alpha(alpha, m):
    alpha = mpf(alpha)
    beta = 1 + 1 / alpha
    muV = beta * gamma(1 + 1 / alpha)
    if m <= 0:
        return mpf(0)
    if m >= muV:
        return mpf(1)
    f = lambda w: m * (1 - exp(-w ** alpha)) - beta * trunc_mean(alpha, w)
    # bracket the positive root
    lo, hi = mpf("1e-6"), mpf(1)
    while f(hi) > 0:
        hi *= 2
    for _ in range(90):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 1 - exp(-((lo + hi) / 2) ** alpha)


def m_inverse(alpha, p):
    alpha = mpf(alpha)
    beta = 1 + 1 / alpha
    return beta / p * quad(lambda v: (-log(1 - v)) ** (1 / alpha), [0, p])


print("== mu_V = (1 + 1/alpha) Gamma(1 + 1/alpha)")
for a in ("0.5", "1", "2", "3", "4"):
    al = mpf(a)
    print("  alpha =", a, " mu_V =", mp.nstr((1 + 1 / al) * gamma(1 + 1 / al), 8))

print("== Gaussian-Weibull frontier at alpha = 1, b = 0: must reproduce the uniform table")
print("   (new kappa = a r s_N = 2 x old rate; r/sqrt N = sqrt 3 * new kappa)")
for rs in ("0.1", "0.5", "1", "2", "5", "10", "20"):
    k_new = mpf(rs) / sqrt(3)
    print("  r/sqrtN =", rs, " R =", mp.nstr(100 * frontier(1, k_new), 6), "%")

print("== frontier at kappa = 0.1, 1, 10 (b = 0) for the exponents of the figure")
for a in ("0.5", "1", "2", "3"):
    print("  alpha =", a, [mp.nstr(100 * frontier(a, k), 5) for k in ("0.1", "1", "10")])

print("== clause frontier p_alpha(m)")
print("  alpha = 1, m = 1.5 (uniform case, must be 0.90335038):", mp.nstr(p_alpha(1, mpf("1.5")), 10))
for a in ("0.5", "2", "3"):
    al = mpf(a)
    muV = (1 + 1 / al) * gamma(1 + 1 / al)
    row = []
    for frac in ("0.25", "0.5", "0.75"):
        m = mpf(frac) * muV
        p = p_alpha(a, m)
        back = m_inverse(a, p)
        row.append((frac, mp.nstr(p, 7), "inverse check", mp.nstr(back - m, 3)))
    print("  alpha =", a, row)

print("== simple reserve 1 - exp(-m^alpha) never exceeds p_alpha(m)")
for a in ("0.5", "1", "2", "3"):
    al = mpf(a)
    muV = (1 + 1 / al) * gamma(1 + 1 / al)
    ok = all(p_alpha(a, mpf(j) / 10 * muV) >= 1 - exp(-(mpf(j) / 10 * muV) ** al) - mpf("1e-12") for j in range(1, 10))
    print("  alpha =", a, ok)

print("== design threshold: sup_p p/m_alpha(p)  (k_c = (B-1)/2 times this)")
for a in ("0.5", "1", "2", "3", "4"):
    best, arg = mpf(0), None
    for j in range(1, 2000):
        p = mpf(j) / 2000
        r = p / m_inverse(a, p)
        if r > best:
            best, arg = r, p
    print("  alpha =", a, " sup ratio on grid =", mp.nstr(best, 7), " at p =", mp.nstr(arg, 4),
          " ratio at p=0.0005:", mp.nstr(mpf("0.0005") / m_inverse(a, mpf("0.0005")), 6))
