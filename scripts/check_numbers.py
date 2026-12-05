"""Recompute every number in the paper 'The Invisible Hand's Coordination Trap' from the displayed equations.
Written independently of the programs that first produced the numbers; uses only the displayed equations."""
import math
import numpy as np
from scipy import integrate, optimize
from scipy.stats import norm

phi, Phi = norm.pdf, norm.cdf

print("== Theorem 2: root of (1-h^2)Phi(h) = h phi(h)")
f = lambda h: (1 - h * h) * Phi(h) - h * phi(h)
h0 = optimize.brentq(f, 0.1, 1.0, xtol=1e-15)
cstar = (phi(h0) + h0 * Phi(h0)) / (2 * math.sqrt(3))
print(f"h0 = {h0:.10f}  (paper 0.83992368)   c* = {cstar:.10f}  (paper 0.27479023)")
print(f"phi(h0)+h0 Phi(h0) = {phi(h0) + h0 * Phi(h0):.8f}")
print(f"1/(2 sqrt(6 pi)) = {1 / (2 * math.sqrt(6 * math.pi)):.6f} (paper 0.11516);  1/(2 sqrt 3) = {1 / (2 * math.sqrt(3)):.6f} (paper 0.28868)")

print("\n== Theorem 1 table (b = 0): R(kappa, 0), kappa = (r/sqrt N)/(2 sqrt 3)")


def frontier(kappa, b):
    """inf_h E[(1+D/h)_+], D = Z - b - E, E ~ Exp(rate kappa). Direct double definition, not the paper's formula."""
    if b + 1 / kappa <= 0:
        return 1.0, float("inf")

    def trunc(h):  # E[D 1{D >= -h}]
        g = lambda z: phi(z) * integrate.quad(lambda e: (z - b - e) * kappa * math.exp(-kappa * e), 0, z - b + h)[0]
        return integrate.quad(g, b - h, b - h + 40, limit=200)[0]

    def prob(h):
        g = lambda z: phi(z) * (1 - math.exp(-kappa * (z - b + h)))
        return integrate.quad(g, b - h, b - h + 40, limit=200)[0]

    hi = 1.0
    while trunc(hi) > 0:
        hi *= 2
    h = optimize.brentq(trunc, 1e-9, hi, xtol=1e-12)
    return prob(h), h


paper = {0.1: 2.70, 0.5: 12.50, 1: 22.86, 2: 38.81, 5: 65.14, 10: 81.70, 20: 91.49}
for ratio, val in paper.items():
    R, h = frontier(ratio / (2 * math.sqrt(3)), 0.0)
    print(f"r/sqrt N = {ratio:5}:  R = {100 * R:6.2f}%  (paper {val:.2f}%)   h* = {h:.4f}   small-ratio law c* ratio = {100 * cstar * ratio:6.2f}%")

# the paper's own closed inner integrals (Section 'Numerical interpretation') against the direct definition
kappa, b, h = 0.7, 0.3, 1.1
P = lambda u: 1 - math.exp(-kappa * u)
lhs = integrate.quad(lambda z: phi(z) * ((z - b) * P(z - b + h) - P(z - b + h) / kappa + (z - b + h) * math.exp(-kappa * (z - b + h))), b - h, 40)[0]
rhs = integrate.quad(lambda z: phi(z) * integrate.quad(lambda e: (z - b - e) * kappa * math.exp(-kappa * e), 0, z - b + h)[0], b - h, 40)[0]
print(f"closed inner integral vs direct: {lhs:.10f} vs {rhs:.10f}")

print("\n== Theorem 3: p(m)")


def p_of_m(m):
    if m <= 0:
        return 0.0, 0.0
    if m >= 2:
        return 1.0, float("inf")
    g = lambda z: m * (1 - math.exp(-z)) - 2 * (1 - (z + 1) * math.exp(-z))
    z = optimize.brentq(g, 1e-9, 200)
    return 1 - math.exp(-z), z


for m, simple, seq in ((0.5, 39.35, 42.32), (1, 63.21, 71.53), (1.5, 77.69, 90.33), (2, 86.47, 100.0)):
    p, z = p_of_m(m)
    print(f"m = {m}: simple reserve {100 * (1 - math.exp(-m)):.2f}% (paper {simple});  p(m) = {100 * p:.2f}% (paper {seq});  z* = {z}")

print("\n== Theorem 5: design table, B = 1.25")
B = 1.25
m_of_p = lambda p: 2 * (1 + (1 - p) * math.log(1 - p) / p) if 0 < p < 1 else (0.0 if p == 0 else 2.0)
for k, pa, ma, na in ((0.0, 100.0, 2.0, 0.5), (0.025, 96.23, 1.743, 0.3068), (0.0625, 68.38, 0.935, 0.1081), (0.1, 29.16, 0.325, 0.0158), (0.125, 0, 0, 0), (0.15, 0, 0, 0)):
    if k == 0:
        p, m = 1.0, 2.0
    elif k >= (B - 1) / 2:
        p, m = 0.0, 0.0
    else:
        g = lambda p: 2 * (-math.log(1 - p) - p) / p ** 2 - (B - 1) / (2 * k)
        p = optimize.brentq(g, 1e-9, 1 - 1e-12)
        m = m_of_p(p)
    net = p / 2 - k * m / (B - 1)
    # brute-force check of the maximiser
    grid = np.linspace(1e-6, 1 - 1e-9, 200001)
    obj = grid / 2 - k * 2 * (1 + (1 - grid) * np.log(1 - grid) / grid) / (B - 1)
    print(f"k = {k:6.4f}: p* = {100 * p:6.2f}% (paper {pa});  m* = {m:.3f} (paper {ma});  net = {net:.4f} (paper {na});  grid max {max(obj.max(), 0):.4f}")
# check p(m) and m(p) are inverse
for m in (0.3, 1.0, 1.7):
    print(f"inverse check m = {m}: m(p(m)) = {m_of_p(p_of_m(m)[0]):.10f}")

print("\n== Annex A: Kyle example")
for beta, sig in ((0.5, 1.0), (1.0, 1.0), (2.0, 0.7)):
    eta = beta ** 2 / (beta ** 2 + sig ** 2)
    Pi = beta * sig ** 2 / (beta ** 2 + sig ** 2)
    print(f"beta {beta}, sigma {sig}: Pi^2 = {Pi ** 2:.6f}, sigma^2 eta(1-eta) = {sig ** 2 * eta * (1 - eta):.6f}")
print(f"2/pi = {2 / math.pi:.6f}; E[2 S a - a^2] with a = sign(S) sqrt(2/pi): {2 * math.sqrt(2 / math.pi) * math.sqrt(2 / math.pi) - 2 / math.pi:.6f}")

print("\n== Annex B: theta = 1.5")
theta = 1.5
g = lambda lam: math.log(1 + 2 * lam) / lam
lam_c = optimize.brentq(lambda l: g(l) - theta, 1e-6, 5)
print(f"lambda_c = {lam_c:.8f} (paper 0.36680049)")


def schedule(lam, eta):
    """capped schedule q = min(1, a exp(lam(theta - eta z))); returns a, B, J_eta, J1, J2 via the paper's scalar equations"""
    k = lam * eta
    # z0 solves 1 - k/(1+k) e^{-z0} = exp(k z0 - lam theta)
    fz = lambda z0: 1 - k / (1 + k) * math.exp(-z0) - math.exp(k * z0 - lam * theta)
    # a solution with z0 >= 0 exists iff a(z0=0) >= ... ; otherwise the schedule is uncapped
    if fz(0.0) < 0:
        return None
    z0 = optimize.brentq(fz, 0.0, theta / eta + 50)
    a = 1 - k / (1 + k) * math.exp(-z0)
    Bq = 1 - (z0 + 1) * math.exp(-z0) + math.exp(-z0) * (z0 / (1 + k) + 1 / (1 + k) ** 2)
    Je = eta * (z0 - 1 + math.exp(-z0))
    return a, Bq, Je, Je + (eta - 1) * Bq, Je - (2 - eta) * Bq, z0


def direct(lam, eta, a, z0):
    """J1, J2 by direct numerical integration of the functionals for the schedule"""
    q = lambda z: min(1.0, a * math.exp(lam * (theta - eta * z)))
    E = lambda fn: integrate.quad(lambda z: fn(z) * math.exp(-z), 0, z0)[0] + integrate.quad(lambda z: fn(z) * math.exp(-z), z0, 80)[0]
    aa = E(q)
    EZq = E(lambda z: z * q(z))
    D = E(lambda z: q(z) * math.log(q(z))) - aa * math.log(aa)
    return aa, theta * aa - EZq - D / lam, theta * aa - 2 * EZq - D / lam


s = schedule(0.8, 1.3)
print("scalar equations:", [round(x, 8) for x in s[:5]], " direct:", [round(x, 8) for x in direct(0.8, 1.3, s[0], s[5])])

Jstar_c = schedule(lam_c, 1.0)[3]
right = (1 + 2 * lam_c) ** -2
print(f"at lambda_c: J* = {Jstar_c:.8f}; right-hand attainable = (1+2 lam_c)^-2 = {right:.8f}; ratio = {100 * right / Jstar_c:.2f}% (paper 58.79%)")
lam_full = optimize.brentq(lambda l: schedule(l, 1.0)[4], lam_c, 5)
print(f"first best financially feasible from lambda = {lam_full:.8f} (paper 1.08206734)")
# frontier just above lambda_c via the multiplier
for lam in (lam_c + 1e-4, 0.5, 0.8, 1.0):
    Js = schedule(lam, 1.0)
    if Js[4] >= 0:
        print(f"lambda {lam:.4f}: ratio 1")
        continue
    eta = optimize.brentq(lambda e: schedule(lam, e)[4], 1.0, 2 - 1e-9)
    print(f"lambda {lam:.4f}: eta = {eta:.6f}, J^V/J* = {100 * schedule(lam, eta)[3] / Js[3]:.2f}%")
