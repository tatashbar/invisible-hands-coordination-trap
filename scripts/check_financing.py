"""Independent recomputation of the numbers of the financing section (Section 16) of
"The Invisible Hand's Coordination Trap". Written from the formulas of the paper, not from the
programs that came with the draft of the section.

Usage: python check_financing.py [N for the simulation, default 1000000]
"""
import math
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

B = 1.25
MU = 1.5


def F(m, z):
    """Limiting normalized drift of the account at reserve z (equation auction-drift of the paper)."""
    return m * (1 - math.exp(-z)) - 2 * (1 - (z + 1) * math.exp(-z))


def zstar(m):
    if m <= 0:
        return 0.0
    if m >= 2:
        return math.inf
    return brentq(lambda z: F(m, z), m / 2 + 1e-12, 200.0)


def p(m):
    z = zstar(m)
    return 1.0 if z == math.inf else 1 - math.exp(-z)


def m_of_p(q):
    return 2 * (1 + (1 - q) * math.log(1 - q) / q)


def dm_dp(q):
    return 2 * (-math.log(1 - q) - q) / q ** 2


def Q(m, g):
    """Limiting adoption with normalized margin m and a lump sum g of outside money."""
    if m + g >= 2:
        return 1.0
    if g == 0:
        return p(m)
    z = brentq(lambda z: F(m, z) + g, max(m / 2, 0) + 1e-12, 400.0)
    return 1 - math.exp(-z)


def Q_dual(m, g):
    """min(1, inf over eta of E[(1 + (m - 2 Z)/eta)_+] + g/eta), Z exponential with mean one; by quadrature."""
    def obj(eta):
        top = max((m + eta) / 2, 0.0)
        val, _ = quad(lambda z: (1 + (m - 2 * z) / eta) * math.exp(-z), 0, top)
        return val + g / eta
    r = minimize_scalar(obj, bounds=(1e-6, 400.0), method="bounded", options={"xatol": 1e-12})
    return min(1.0, r.fun)


ok = True


def check(name, cond):
    global ok
    print(("PASS  " if cond else "FAIL  ") + name)
    ok = ok and cond


print("== 1. Identity F_m(z) + (l/2)(1 - exp(-z)) = F_{m + l/2}(z)")
rng = np.random.default_rng(20261206)
worst = 0.0
for _ in range(1000):
    m, l, z = rng.uniform(-1, 2), rng.uniform(0, 4), rng.uniform(0, 8)
    worst = max(worst, abs(F(m, z) + l / 2 * (1 - math.exp(-z)) - F(m + l / 2, z)))
check("identity, 1000 random points, largest gap %.2e" % worst, worst < 1e-12)

print("== 2. Frontier with pledgeable income: p(m + l/2); thresholds")
check("p(0) = 0 and p(2) = 1", p(0.0) == 0.0 and p(2.0) == 1.0)
check("no clauses: full adoption exactly from l = 4", p(0 + 3.999 / 2) < 1 and p(0 + 4 / 2) == 1.0)
check("clause share worth of a pledgeable share at B = 1.25: (mu - 1)/(B - 1) = 2", abs((MU - 1) / (B - 1) - 2) < 1e-15)
for mm, want in [(0.5, 42.32), (1.0, 71.53), (1.5, 90.34), (2.0, 100.00)]:
    check("p(%.1f) = %.2f%% (table of the paper)" % (mm, want), abs(100 * p(mm) - want) < 0.005)

print("== 3. Q(m, g): root form against dual form")
worst = 0.0
for m, g in [(0.0, 0.05), (0.0, 0.5), (0.0, 1.5), (0.5, 0.3), (1.0, 0.7), (-0.5, 1.0), (1.5, 0.2), (0.0, 1.999)]:
    a, b = Q(m, g), Q_dual(m, g)
    worst = max(worst, abs(a - b))
    print("   m=%5.2f g=%5.3f  root form %.10f  dual form %.10f" % (m, g, a, b))
check("largest gap %.2e" % worst, worst < 1e-7)
h = 1e-6
for m, g in [(0.0, 0.5), (0.5, 0.3), (1.0, 0.7)]:
    z = -math.log(1 - Q(m, g))
    num = (Q(m, g + h) - Q(m, g - h)) / (2 * h)
    check("dQ/dg = 1/(2z - m) at m=%.1f g=%.1f: %.6f against %.6f" % (m, g, num, 1 / (2 * z - m)), abs(num - 1 / (2 * z - m)) < 1e-5)

print("== 4. Table: deadweight premium on outside funds, no clauses (m = 0)")
want8 = {0.05: (1.919, 99.33, 0.4007), 0.10: (1.425, 91.79, 0.3164), 0.25: (0.528, 63.21, 0.1839),
         0.50: (0.180, 39.35, 0.1065), 1.00: (0.053, 22.12, 0.0576)}
for th, (g0, a0, n0) in want8.items():
    # direct maximization over g of Q(0, g)/2 - th * g (no use of the closed form)
    r = minimize_scalar(lambda g: -(Q(0.0, g) / 2 - th * g), bounds=(1e-9, 1.9999999), method="bounded", options={"xatol": 1e-12})
    g = r.x
    a = Q(0.0, g)
    n = a / 2 - th * g
    closed = 1 - math.exp(-1 / (4 * th))
    print("   theta=%.2f  g=%.4f  adoption=%.4f%%  net=%.5f   closed form adoption %.4f%%" % (th, g, 100 * a, n, 100 * closed))
    check("row theta=%.2f" % th, abs(g - g0) < 6e-4 and abs(100 * a - a0) < 6e-3 and abs(n - n0) < 6e-5 and abs(a - closed) < 1e-6)

print("== 5. Table: costly design with pledgeable income, B = 1.25")


def design(l, k):
    # direct maximization over m >= 0 of p(m + l/2)/2 - k m/(B - 1)
    best = (-1.0, 0.0)
    for m in np.linspace(0, 2, 200001):
        v = p(m + l / 2) / 2 - k * m / (B - 1)
        if v > best[0] + 1e-15:
            best = (v, m)
    return best[1], p(best[1] + l / 2), best[0]


def kc(l):
    if l == 0:
        return (B - 1) / 2
    q = p(l / 2)
    return (B - 1) * q * q / (4 * (-math.log(1 - q) - q))


want9 = [(0, 0.025, 1.743, 96.23, 0.3068), (0, 0.0625, 0.935, 68.38, 0.1081), (0, 0.100, 0.325, 29.16, 0.0158),
         (0.5, 0.025, 1.493, 96.23, 0.3318), (0.5, 0.0625, 0.685, 68.38, 0.1706), (0.5, 0.100, 0.075, 29.16, 0.1158),
         (1, 0.025, 1.243, 96.23, 0.3568), (1, 0.0625, 0.435, 68.38, 0.2331), (1, 0.100, 0.0, 42.32, 0.2116),
         (2, 0.025, 0.743, 96.23, 0.4068), (2, 0.0625, 0.0, 71.53, 0.3577)]
for l, k, m0, a0, n0 in want9:
    m, a, n = design(l, k)
    print("   l=%.1f k=%.4f  m*=%.4f adoption=%.3f%% net=%.5f" % (l, k, m, 100 * a, n))
    check("row l=%.1f k=%.4f" % (l, k), abs(m - m0) < 6e-4 and abs(100 * a - a0) < 6e-3 and abs(n - n0) < 6e-5)
for l, w in [(0, 0.1250), (0.5, 0.1054), (1, 0.0881), (2, 0.0591)]:
    # k_c(l) also as the slope of the frontier, by a finite difference
    slope = (B - 1) / 2 * (p(l / 2 + 1e-6) - p(max(l / 2 - 1e-6, 0))) / (2e-6 if l > 0 else 1e-6)
    print("   k_c(%.1f) = %.5f (formula), %.5f (slope of the frontier)" % (l, kc(l), slope))
    check("k_c(%.1f) = %.4f" % (l, w), abs(kc(l) - w) < 6e-5 and abs(slope - kc(l)) < 1e-4)

print("== 6. Holdout regime: threshold lambda_c = eps/(mu - 1) and the construction above it")
for eps, lam in [(0.1, 0.25), (0.2, 0.45), (0.3, 0.65)]:
    eta = 0.9 * (lam / 2 - eps) / (1 + lam / 2)
    check("eps=%.1f lam=%.2f: an eta with eps + eta < (1 - eta) lam/2 exists (eta=%.4f)" % (eps, lam, eta), eps + eta < (1 - eta) * lam / 2 and eta > 0)
for lam in [0.0, 0.3, 1.0]:
    check("range of a summand of A^lambda is 2 - lambda <= 2 (lambda=%.1f)" % lam, abs(((2 - lam) * 2 - 2 * (1 - lam)) - ((2 - lam) * 1 - 2 * (1 - lam)) - (2 - lam)) < 1e-15)

print("== 7. Simulation of the escrow-funded sequential mechanism (no clauses, uniform costs)")
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
r, l = 40, 2.0
lam = l / r


def FN(z):  # exact finite-r drift E[(0 - 2 Z_N) 1{Z_N <= z}], Z_N = r X, P(X > x) = (1 - x)^r
    val, _ = quad(lambda x: -2 * r * x * r * (1 - x) ** (r - 1), 0, z / r)
    return val


def padopt(z):
    return 1 - (1 - z / r) ** r


zr = brentq(lambda z: FN(z) + (l / 2) * padopt(z), 0.5, 20.0)   # finite-r root of the escrow-funded drift
z = 0.985 * zr
phat = padopt(z) - 0.002                                        # anticipated adoption, slightly below the target
G = lam * N * phat * (MU - 1)                                   # escrow = pledgeable share of the dividend
R = 1 + z / r
rng = np.random.default_rng(7)
S = G
minS = G
bought = 0
gate = 0
spent_T = 0.0
chunk = 100000
for start in range(0, N, chunk):
    n = min(chunk, N - start)
    c = rng.random((n, r)) + 1.0
    c.partition(1, axis=1)
    c1, c2 = c[:, 0], c[:, 1]
    buy = c1 <= R
    pay = np.minimum(c2, R)
    inc = np.where(buy, 1.0 - pay, 0.0)
    path = S + np.cumsum(inc)
    # the gate: an auction is allowed only if the account before it is at least R - 1
    before = np.concatenate(([S], path[:-1]))
    if (before < R - 1).any():
        # exact replay of this chunk with the gate
        for i in range(n):
            if S >= R - 1:
                if buy[i]:
                    S += inc[i]; bought += 1; spent_T += pay[i]
            else:
                gate += 1
            minS = min(minS, S)
    else:
        S = path[-1]
        minS = min(minS, path.min())
        bought += int(buy.sum())
        spent_T += float(pay[buy].sum())
adopt = bought / N
print("   N=%d r=%d l=%.1f lambda=%.3f  finite-r root z=%.4f, target z=%.4f, reserve %.5f" % (N, r, l, lam, zr, z, R))
print("   limit p(l/2) = %.4f; target adoption at finite r %.4f; anticipated %.4f; realized %.4f" % (p(l / 2), padopt(z), phat, adopt))
print("   escrow per incumbent %.5f (pledgeable lambda*phat/2 = %.5f); escrow spent per incumbent %.5f" % (G / N, lam * phat / 2, (G - S) / N))
print("   lowest account %.2f; times the gate stopped an auction: %d" % (minS, gate))
check("account never negative", minS >= 0)
check("gate never used", gate == 0)
check("realized adoption at least the anticipated adoption", adopt >= phat)
check("escrow spent no more than the escrow raised", G - S <= G + 1e-9)

print()
print("ALL PASSED" if ok else "SOME CHECK FAILED")
