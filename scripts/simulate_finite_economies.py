"""Simulation checks (finite economies) of Theorems 1, 2 and 4. Not proofs."""
import math
import sys
import numpy as np
from scipy import optimize

rng = np.random.default_rng(20261205)

print(f"p(1.5) to 8 digits: ", end="")
g = lambda z: 1.5 * (1 - math.exp(-z)) - 2 * (1 - (z + 1) * math.exp(-z))
z = optimize.brentq(g, 1e-9, 200, xtol=1e-15)
print(f"{1 - math.exp(-z):.8f}")


def finite_opt(N, r, eps, samples):
    """Exact finite problem by Monte Carlo: D = A_N - v, v = 1 + eps + 2 X, X = min of r uniforms.
    Returns the adoption of the threshold rule at the root of E[D 1{D >= -h}] = 0."""
    A = np.empty(samples)
    chunk = max(1, 20_000_000 // N)
    for s in range(0, samples, chunk):
        n = min(chunk, samples - s)
        A[s:s + n] = 2 * rng.random((n, N)).mean(axis=1)  # psi = 2C-2 uniform on [0,2]
    X = 1 - rng.random(samples) ** (1.0 / r)  # min of r uniforms on [0,1]
    D = A - 1 - eps - 2 * X
    Ds = np.sort(D)[::-1]  # descending: select the largest D first
    cs = np.cumsum(Ds)
    k = np.searchsorted(-cs, 0, side="left")  # first index where the cumulative sum turns negative
    if k >= samples:
        return 1.0
    return k / samples


print("\n== Theorem 1 at finite N (critical regime), compared with the limit table")
for N, r, lim in ((2500, 25, 12.50), (2500, 50, 22.86), (2500, 100, 38.81), (10000, 100, 22.86)):
    p = finite_opt(N, r, 0.0, 400_000)
    print(f"N = {N}, r = {r} (r/sqrt N = {r / math.sqrt(N)}): finite optimum {100 * p:.2f}%   limit {lim}%")

print("\n== Theorem 2 at finite N (subcritical): p / (r/sqrt N) against c* = 0.27479")
for N, r in ((10000, 5), (10000, 10), (40000, 10), (40000, 20)):
    p = finite_opt(N, r, 0.0, 400_000 if N <= 10000 else 200_000)
    print(f"N = {N}, r = {r}: p = {100 * p:.3f}%, p/(r/sqrt N) = {p / (r / math.sqrt(N)):.4f}")

print("\n== Theorem 4: sequential self-financing mechanism (advance clauses), one long project per row")


def sequential(N, r, m, zfrac, C, seed):
    """eps = 0; P_N = 1 + m/r (financing per unit); costs uniform on [1,2]; reserve R(z) = 1 + z/r.
    Returns adoption fraction, minimum account balance, number of target auctions refused."""
    g = np.random.default_rng(seed)
    P = 1 + m / r
    gz = lambda z: m * (1 - math.exp(-z)) - 2 * (1 - (z + 1) * math.exp(-z))
    zstar = optimize.brentq(gz, 1e-9, 200) if m < 2 else 6.0
    zt = zfrac * zstar
    L = min(N, math.ceil(C * math.sqrt(N * math.log(N))))
    # two lowest of r uniforms: lowest = 1 - U1^(1/r); second lowest given the lowest
    low = 1 - g.random(N) ** (1.0 / r)
    second = low + (1 - low) * (1 - g.random(N) ** (1.0 / (r - 1)))
    Rseed, Rt = (m / 2) / r, zt / r  # reserves measured above the cost floor 1
    S, minS, bought, refused = 0.0, 0.0, 0, 0
    need = max(0.0, Rt - m / r)
    for i in range(N):
        if i >= L and S >= need:
            R = Rt
        else:
            R = Rseed
            refused += i >= L
        if low[i] <= R:
            pay = min(second[i], R)
            S += (m / r) - pay  # P_N - T_i, with the floor 1 subtracted from both
            bought += 1
            minS = min(minS, S)
    return bought / N, minS, refused, zstar, L


for N, r, m, zfrac, C in ((1_000_000, 50, 1.0, 0.95, 1.0), (1_000_000, 50, 1.0, 1.0, 1.0), (1_000_000, 50, 0.5, 0.95, 1.0), (1_000_000, 50, 1.5, 0.95, 1.0), (4_000_000, 100, 1.0, 0.98, 1.0)):
    ad, minS, refused, zstar, L = sequential(N, r, m, zfrac, C, 7)
    target = 1 - (1 - zfrac * zstar / r) ** r
    plim = 1 - math.exp(-zstar)
    print(f"N = {N}, r = {r}, m = {m}, target reserve {zfrac} z*: adoption {100 * ad:.2f}% (target-reserve rate {100 * target:.2f}%, limit p(m) {100 * plim:.2f}%), "
          f"lowest balance {minS:.3g}, seed auctions {L}, target auctions refused {refused}")
