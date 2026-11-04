#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Checker's combination of its own upper bounds (each raised by one unit in the last printed digit) into
V_PL >= 1 - 2(I3 + J_H) - 1.5 Q' - 2 mu5 - 15 mu6   (tier 2)   and the same with J superset (tier 1).
Inputs (uniform over tau in [149/2000, 5/67] by monotonicity of I3, J_H, J, mu5, mu6 in tau; Q' run on the
tau-interval): outputs/li-checks/strips.txt (g = 5/67), outputs/li-checks/bb_measure_uniform.txt, Q' from argv[1]
if given (outputs/li-checks/q_prime_1_4096.txt).
Written on 28 Oct 2026 by an AI checking agent, independently of the programs in scripts/ (Jacob Sussman)."""
import sys
from fractions import Fraction as Fr
I3 = Fr('0.0125849') + Fr('1e-7'); JH = Fr('0.1026783') + Fr('1e-7'); J = Fr('0.1204330') + Fr('1e-7')
mu5 = Fr('7.5559672e-04') + Fr('1e-11'); mu6 = Fr('2.2135659e-05') + Fr('1e-13')
Q = Fr(sys.argv[1]) if len(sys.argv) > 1 else Fr('2.6814477e-03') + Fr('1e-10')
rest = Fr(3, 2) * Q + 2 * mu5 + 15 * mu6
print("Q' used = %.7e" % float(Q))
print("tier 2: V_PL >= %.6f" % float(1 - 2 * (I3 + JH) - rest))
print("tier 1: V_PL >= %.6f" % float(1 - 2 * (I3 + J) - rest))
