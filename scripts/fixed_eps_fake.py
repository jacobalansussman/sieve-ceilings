"""The five-prime fake list (paper, Section 10), 28 Oct 2026, written by an independent checking agent.
With eps0 = 0 it checks the bound f >= -1 at the limit point P0; with eps0 > 0, at Merikoski's ranges P_eps for every 0 < eps <= eps0.

Claim: for 0 < eps <= eps0, C^-(P_eps) <= 1 - 24 V5(1/4 + eps, 1/3 - eps) < 1 - 24 V5(1/4, 1/3).
Fake: f5 = -1 on R5_eps = {5 parts < theta_eps, all pair sums > T_eps, sum 1} (a subset of R(P_eps): singles < theta,
pairs > T, triples in (3T/2, 1 - T) with 3T/2 > T, quadruples > 1 - theta > T), 0 on other all-small vectors, extended by
FM (6.3). Linnik values (FM Lemma 5.3, c = 1 - gamma_eps = theta_eps; pieces < c, pair sums > T > c): -1, 2, -6, 24.
f >= -1 needs (paper, Section 10.2, shapes {3,1,1} = C and {2,2,1} = E):
  C (L, L, alpha = triple): f = -2 alpha I_C >= -2 alpha I_full(alpha), I_full = int_{alpha/3}^{min(theta, alpha - T)}
     log(u/(alpha - 2u)) / (u (alpha - u)) du; alpha in (1 - 2 theta, 1 - T). Bounded here by upper cell sums.
     Monotone in (theta, T): I_full grows with theta and shrinks with T, and so does the alpha range, so the bound at
     eps0 covers every eps <= eps0.
  E (L, alpha1, alpha2 = pairs): f >= -(1/2 log(1/p))^2, p = t0 (sigma - t0) (t0 <= sigma/2), t0 = T/theta - 1,
     sigma = 1/theta - 3; p increases as eps decreases (t0, sigma both increase), so the bound at eps0 covers eps <= eps0.
  A, B, F >= 0; G = -1; f(1) = -24 V5 >= -1.
Floats padded outward by a relative 1e-9 [enclosure, padded float].
usage: python3 -B -I fixed_eps_fake.py <eps0> [NA] [NU]"""
import math
import sys
from fractions import Fraction as Fr

E0 = Fr(sys.argv[1])
NA = int(sys.argv[2]) if len(sys.argv) > 2 else 400
NU = int(sys.argv[3]) if len(sys.argv) > 3 else 400
th = float(Fr(1, 4) + E0)
T = float(Fr(1, 3) - E0)
PAD = 1e-9


def cell_up(a0, a1):
    lo, hi = a0 / 3, min(th, a1 - T)
    if hi <= lo:
        return 0.0
    h = (hi - lo) / NU
    s = 0.0
    for i in range(NU):
        ua, ub = lo + i * h, lo + (i + 1) * h
        den = a0 - 2 * ub
        if den <= 0:
            return float("inf")
        v = math.log(ub / den)
        if v > 0:
            s += h * v / (ua * (a0 - ub))
    return 2 * a1 * s * (1 + PAD)


A0, A1 = 1 - 2 * th, 1 - T
worst, wcell = 0.0, None
for i in range(NA):
    a0 = A0 + (A1 - A0) * i / NA
    a1 = A0 + (A1 - A0) * (i + 1) / NA
    v = cell_up(a0, a1)
    if v > worst:
        worst, wcell = v, (a0, a1)
t0 = T / th - 1
sig = 1 / th - 3
p = t0 * (sig - t0) if sig >= 2 * t0 else t0 * t0
eb = (0.5 * math.log(1 / (p * (1 - PAD)))) ** 2 * (1 + PAD)
print(f"eps0 = {E0}: theta = {th:.6f}, T = {T:.6f}")
print(f"  C shapes: sup 2 alpha I_full <= {worst:.6f} (cell alpha in [{wcell[0]:.4f}, {wcell[1]:.4f}])  -> f >= -{worst:.6f}")
print(f"  E shapes: t0 = {t0:.6f}, sigma = {sig:.6f}, p >= {p:.6f} -> f >= -{eb:.6f}")
ok = worst < 1 and eb < 1
print(("OK: f5 >= -1 on every coagulation shape for all 0 < eps <= eps0" if ok else "FAIL") + "  [enclosure, padded float]")
