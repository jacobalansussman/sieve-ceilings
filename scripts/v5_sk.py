"""Floating-point value of V5(theta, T), the mass of the five-prime shape; I5 = V5(1/4, 1/3) (paper, Section 11).
Written 28 Oct 2026 by an independent checking agent, with no code taken from earlier programs.

V5 = int over x1<=...<=x5 < theta, x1+x2 > T, sum 1 of dx1..dx4/(x1...x5)
   = (1/120) * int over the UNORDERED set Omega = {all x_i < theta, all pair sums > T, sum 1}
   = (1/20)  * int over Omega with only x1 <= x2 <= x3 imposed (x4, x5 free), x4 integrated in closed form:
     for fixed x1<=x2<=x3, s = 1 - x1 - x2 - x3 (= x4 + x5), x4 runs over (a, b) with
       a = max(s - theta, T - x1), b = min(theta, s - T + x1), and s > T;
       int_a^b dx4 / (x4 (s - x4)) = (1/s) [log(x4/(s - x4))]_a^b.
Nested Gauss-Legendre in x3, x2, x1 with ALL breakpoints (computed automatically as intersections of the affine
forms that bound the pieces), so each piece is analytic.  [float]
usage: python3 -B -I v5_sk.py <theta> <T> [n]"""
import math
import sys
from fractions import Fraction as Fr
from itertools import combinations

TH = Fr(sys.argv[1])
T = Fr(sys.argv[2])
NGL = int(sys.argv[3]) if len(sys.argv) > 3 else 20
th, tt = float(TH), float(T)


def gl(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(200):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-17:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


X, W = gl(NGL)

# affine forms in (x1, x2) giving x3-breakpoints: (c0, c1, c2) means c0 + c1 x1 + c2 x2
F3 = [
    (1 - TH - T, 0, -1),      # s - theta = T - x1  (also theta = s - T + x1)
    (1 - 2 * TH, -1, -1),     # s - theta = theta
    (1 - 2 * T, 1, -1),       # T - x1 = s - T + x1
    (1 - T, -1, -1),          # s = T
    (0, 0, 1),                # x3 = x2 (lower limit)
    (TH, 0, 0),               # x3 = theta (upper limit)
    (1 - TH - T + 0, 0, -1),
    (Fr(1, 2), Fr(-1, 2), Fr(-1, 2)),  # x3 = s - x3?  harmless extra
]


def inner(x1, x2, x3):
    s = 1 - x1 - x2 - x3
    if s <= tt:
        return 0.0
    a = max(s - th, tt - x1)
    b = min(th, s - tt + x1)
    if b <= a:
        return 0.0
    return (math.log(b / (s - b)) - math.log(a / (s - a))) / s / (x1 * x2 * x3)


def quad(f, lo, hi, brk):
    if hi <= lo:
        return 0.0
    pts = sorted(set([lo, hi] + [t for t in brk if lo < t < hi]))
    tot = []
    for u, v in zip(pts, pts[1:]):
        h, m = (v - u) / 2, (v + u) / 2
        tot.append(h * math.fsum(w * f(m + h * x) for x, w in zip(X, W)))
    return math.fsum(tot)


# x2-level breakpoints: affine in x1: x2 where two x3-forms coincide, and the x2 limits
def x2_forms():
    out = []
    for (a0, a1, a2), (b0, b1, b2) in combinations(F3, 2):
        if a2 != b2:
            # a0 + a1 x1 + a2 x2 = b0 + b1 x1 + b2 x2  ->  x2 = (b0 - a0 + (b1 - a1) x1) / (a2 - b2)
            out.append(((b0 - a0) / (a2 - b2), (b1 - a1) / (a2 - b2)))
    out += [(0, 1), (TH, 0), (T, -1)]  # x2 = x1, x2 = theta, x2 = T - x1
    return list(set(out))


F2 = x2_forms()


def x1_breaks():
    out = set()
    for (a0, a1), (b0, b1) in combinations(F2, 2):
        if a1 != b1:
            out.add(float((b0 - a0) / (a1 - b1)))
    return sorted(out)


B1 = x1_breaks()


def f2(x1):
    lo = max(x1, tt - x1)
    hi = th
    brk = [float(c0) + float(c1) * x1 for (c0, c1) in F2]

    def f3(x2):
        brk3 = [float(c0) + float(c1) * x1 + float(c2) * x2 for (c0, c1, c2) in F3]
        return quad(lambda x3: inner(x1, x2, x3), x2, th, brk3)
    return quad(f3, lo, hi, brk)


def V5():
    return quad(f2, 0.0, th, B1) / 20


if __name__ == "__main__":
    v = V5()
    print(f"theta={TH}, T={T}, n={NGL}: V5 = {v:.15f}, 1 - 24 V5 = {1 - 24 * v:.15f}")
