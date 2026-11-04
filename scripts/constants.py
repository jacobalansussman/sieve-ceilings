"""Exact-rational computation of the constants of Theorem M (paper, Sections 8 and 11), 28 Oct 2026.
usage: python3 -B -I constants.py"""
from fractions import Fraction as F
from math import comb, log
eta = F(1, 10**4)
nu = F(1, 12) - 2 * eta
w0 = F(5672, 10000)
inv = 1 / nu**2
Mh = (5 * w0 + 18 * w0**2) * inv
Ph = (5 * w0 + 26 * w0**2) * inv
K = 4523
A = 672 * Mh + K * Ph
print("1/nu^2 at eta = 1e-4:", float(inv))
print("M-hat =", float(Mh), " P-hat =", float(Ph), " A =", float(A), " A <= 8.17e6:", A <= F(817, 100) * 10**6)
print("positive part bound 1 + C(12,2) + C(12,4) + 5 C(12,5) =", 1 + comb(12, 2) + comb(12, 4) + 5 * comb(12, 5))
print("negative part bound 12 + 3 C(12,3) =", 12 + 3 * comb(12, 3))
# omega on [2,3]: max of (1 + log(u-1))/u is 1/t with t log t = 1
t = 1.7
for _ in range(60):
    t -= (t * log(t) - 1) / (log(t) + 1)
print("max of omega on [2,3]: 1/t =", 1 / t, "at u =", 1 + t, "; below w0 = 0.5672:", 1 / t < 0.5672)
lo = F(963602464048102, 10**15)
for e in (F(1, 10**9), F(1, 10**10), F(1, 10**11)):
    print(f"c({float(e):.0e}) >= {float(lo - A * e):.9f}")
print("13 nu > 1 + eta:", 13 * nu > 1 + eta)
