#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Exact-arithmetic checks of the parameter facts used in Claim L and Section 13.2 of the paper, and of
the lattice example of Claim L, step 5.  Usage: python3 -I params_check.py"""
from fractions import Fraction as Fr
import math
def facts(t):
    th, T, nu = (1 + t) / 3, (1 - t) / 2, (1 - 5 * t) / 6
    gam = 1 - th
    out = {
        "theta": th, "T": T, "nu": nu, "gamma_model=1-theta": gam,
        "T - theta == nu": T - th == nu,
        "(a) 1-2T = tau < nu": (1 - 2 * T == t) and t < nu,
        "(b) 5nu > 1/2": 5 * nu > Fr(1, 2),
        "(c1) T + 6nu > 1": T + 6 * nu > 1,
        "(c2) 1 - theta + 6nu > 1": 1 - th + 6 * nu > 1,
        "floor(1/nu)": math.floor(1 / nu),
        "Li n>=4: 5(1+t)/4 <= 3/2(1-t)": Fr(5, 4) * (1 + t) <= Fr(3, 2) * (1 - t),
        "Q0: 0<gamma<1, 0<=theta<1/2, 0<nu<=1-theta": (0 < gam < 1) and (0 <= th < Fr(1, 2)) and (0 < nu <= 1 - th),
        "1-T (max Type I divisor in (TI)) = (1+t)/2": 1 - T,
        "q < c/2 < 1/4 < theta": Fr(1, 4) < th,
        "3T/2 > 1/2 (two-piece lemma)": Fr(3, 2) * T > Fr(1, 2),
    }
    return out
for t in (Fr(5, 67), Fr(149, 2000)):
    print(f"tau = {t} = {float(t):.6f}")
    for k, v in facts(t).items():
        print(f"   {k}: {v if not isinstance(v, Fr) else f'{v} = {float(v):.6f}'}")
# Type I margins: need (2-g)/3 > 1 - theta = (2-tau)/3  <=>  tau > g ; and (TI) FL margin (2-g)/3 - (1+tau)/2 > 0
for g, t in ((Fr(0), Fr(149, 2000)), (Fr(7, 100), Fr(149, 2000)), (Fr(149, 2000), (Fr(149, 2000) + Fr(5, 67)) / 2)):
    print(f"g={float(g):.5f} tau={float(t):.5f}: level (2-g)/3={float((2-g)/3):.5f} > 1-theta={float((2-t)/3):.5f}: {(2-g)/3 > (2-t)/3};"
          f" (TI) FL margin (2-g)/3-(1+tau)/2 = {float((2-g)/3-(1+t)/2):.5f}")
# tau choice for uniformity: tau = max(149/2000, (g + 5/67)/2) lies in [149/2000, 5/67) and is >= Li's (tau0)
for g in (Fr(1, 100), Fr(7, 100), Fr(7437, 100000), Fr(7440, 100000), Fr(7460, 100000)):
    tl = (g + Fr(5, 67)) / 2; t = max(Fr(149, 2000), tl)
    print(f"g={float(g):.5f}: tau_Li={float(tl):.5f}, tau={float(t):.5f}, in [0.0745,5/67): {Fr(149,2000) <= t < Fr(5,67)}, tau>g: {t > g}, tau>=tau_Li: {t >= tl}")
# B3 example
print("B3 example: 1025^3 + 2*2032^3 =", 1025**3 + 2 * 2032**3, "; 133631^2 =", 133631**2, "; shortest/p =", math.hypot(1025, 2032) / 133631)
