"""Second, independent program for the numbers of the paper (Sections 8 and 11). Written 28 Oct 2026 by an
independent checking agent; no code was copied from constants.py or v5_rig_sk.py.
(1) I5 = mu(R5) by nested Gauss-Legendre with the innermost x4-integral done in closed form and every
    break-point of the piecewise structure split out by hand (the break-points are written into the functions below);
    [float] value of 1 - 24 I5, compared with the enclosure printed by v5_rig_sk.py.
(2) Buchstab omega by solving (u w(u))' = w(u-1) with a fine trapezoid scheme; [float] maxima on
    [2,3], [3,4), [4,12].
(3) Theorem M constants with exact rationals (w0 = 0.5672, eta <= 1e-4).
usage: python3 -B -I consts_I5_omega.py"""
import math
import time
from fractions import Fraction as Fr


def gauss_legendre(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def integrate(f, a, b, rule):
    xs, ws = rule
    h = (b - a) / 2
    m = (a + b) / 2
    return h * sum(w * f(m + h * x) for x, w in zip(xs, ws))


def I5(n):
    rule = gauss_legendre(n)

    def inner_x3(x1, x2, x3):
        s = 1 - x1 - x2 - x3
        a = max(x3, s - 0.25)
        b = s / 2
        if a >= b:
            return 0.0
        return math.log((s - a) / a) / (s * x1 * x2 * x3)

    def f_x2(x1, x2):
        lo = max(x2, 0.5 - x1 - x2)
        hi = (1 - x1 - x2) / 3
        if lo >= hi:
            return 0.0
        cs = (0.75 - x1 - x2) / 2
        pts = [lo] + [c for c in (cs,) if lo < c < hi] + [hi]
        return sum(integrate(lambda x3: inner_x3(x1, x2, x3), pts[i], pts[i + 1], rule) for i in range(len(pts) - 1))

    def f_x1(x1):
        lo = max(x1, 1 / 3 - x1)
        hi = (1 - x1) / 4
        if lo >= hi:
            return 0.0
        cands = [(0.5 - x1) / 2, (0.75 - x1) / 3]
        pts = [lo] + sorted(c for c in cands if lo < c < hi) + [hi]
        return sum(integrate(lambda x2: f_x2(x1, x2), pts[i], pts[i + 1], rule) for i in range(len(pts) - 1))

    br = [1 / 9, 1 / 8, 1 / 6, 3 / 16, 1 / 5]
    return sum(integrate(f_x1, br[i], br[i + 1], rule) for i in range(len(br) - 1))


t0 = time.time()
vals = {}
for n in (10, 16, 24, 32):
    vals[n] = I5(n)
    print(f"I5 Gauss-Legendre n={n}: {vals[n]:.15f}   1-24*I5 = {1 - 24 * vals[n]:.15f}   ({time.time() - t0:.1f}s)")
lo_enc, hi_enc = 0.963602464048102, 0.963602464217826
v = 1 - 24 * vals[32]
print(f"the enclosure [{lo_enc}, {hi_enc}] of v5_rig_sk.py contains this float value: {lo_enc <= v <= hi_enc}")

# (2) Buchstab omega: u*w(u) = 1 on [1,2]; (u w)' = w(u-1) for u > 2. Grid step h = 1/M.
M = 20000
h = 1.0 / M
umax = 12
nn = (umax - 1) * M + 1
w = [0.0] * nn  # w[i] = omega(1 + i h)
for i in range(M + 1):
    w[i] = 1.0 / (1 + i * h)
F = 2 * w[M]  # F = u w(u) at u = 2
for i in range(M + 1, nn):
    # trapezoid on (u w)' = w(u-1): w(u-1) at grid points i-M-1, i-M
    F += h * (w[i - M - 1] + w[i - M]) / 2
    w[i] = F / (1 + i * h)


def wmax(a, b):
    ia, ib = int(round((a - 1) * M)), int(round((b - 1) * M))
    return max(w[ia:ib + 1])


print(f"omega max on [2,3]: {wmax(2, 3):.7f}; on [3,4]: {wmax(3, 4):.7f}; on [4,12]: {wmax(4, 12):.7f}; "
      f"omega(12) = {w[-1]:.7f}; e^-gamma = {math.exp(-0.5772156649015329):.7f}")
t = 1.0
for _ in range(60):
    t -= (t * math.log(t) - 1) / (math.log(t) + 1)
print(f"t log t = 1 at t = {t:.12f}; max on [2,3] = 1/t = {1 / t:.12f}")

# (3) Theorem M constants, exact
w0 = Fr(5672, 10000)
eta = Fr(1, 10 ** 4)
nu = Fr(1, 12) - 2 * eta
inv_nu2 = 1 / nu ** 2
Mhat = (5 * w0 + 18 * w0 ** 2) * inv_nu2
Phat = (5 * w0 + 26 * w0 ** 2) * inv_nu2
from math import comb
pos = 1 + comb(12, 2) + comb(12, 4) + 5 * comb(12, 5)
neg = 12 + 3 * comb(12, 3)
K = pos + 1
A = neg * Mhat + K * Phat
print(f"1/nu^2 = {float(inv_nu2):.8f}; Mhat = {float(Mhat):.6f}; Phat = {float(Phat):.6f}; positive part {pos}; "
      f"negative part {neg}; K = {K}; A = {float(A):.4f}; A <= 8.17e6: {A <= Fr(817, 100) * 10 ** 6}")
for e in (Fr(1, 10 ** 9), Fr(1, 10 ** 10), Fr(1, 10 ** 11)):
    print(f"c({float(e):.0e}) >= {lo_enc - float(A * e):.9f}")
print(f"13 nu > 1 + eta at eta = 1e-4: {13 * nu > 1 + eta}; 6*eta < 1/12: {6 * eta < Fr(1, 12)}")
print(f"total {time.time() - t0:.1f}s")
