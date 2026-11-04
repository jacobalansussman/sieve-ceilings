# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Jacob Sussman, 28 Oct 2026 (written with the help of AI agents).  UNIFORM lower bound for V_PL(tau) over tau in [149/2000, 5/67]
(Theorem 3 of the paper, Section 13.3):  V_PL(tau) >= 1 - 2 (I3 + J_H) - (3/2) Q' - 2 mu5 - 15 mu6 for every tau in the
interval, with each measure replaced by the measure of the union of its regions over the interval:
  I3, Q'  from scripts/li_pl_rig_u.py 149/2000 5/67 400000 800,
  J_H     from scripts/li_J_exact_u.py 149/2000 5/67 100000,
  mu5     from scripts/bb_measure.py 5 149/2000 5/67 1/512,  mu6 from ... 6 149/2000 5/67 1/256
(all in outputs/li_uniform_0745.txt).  Inputs raised by one unit in the last printed place.  [enclosure]"""
from fractions import Fraction as Fr
U7 = Fr(1, 10 ** 7)
I3 = Fr('0.0125845') + U7; Q = Fr('0.0025711') + U7; JH = Fr('0.1026734') + U7
M5 = Fr('7.555967e-04') * (1 + Fr(1, 10 ** 6)); M6 = Fr('2.213566e-05') * (1 + Fr(1, 10 ** 6))
V = 1 - 2 * (I3 + JH) - Fr(3, 2) * Q - 2 * M5 - 15 * M6
print('tau in [149/2000, 5/67]: V_PL(tau) >= %.6f' % float(V))
# Tier 1: the same bound with the window-avoiding superset J_S in place of J_H.  This is the value a bridge
# reaches when Type II is applied only to sub-products of n that lie in the window, with no Buchstab step on the
# c-part (the first, simpler version in the paper, Theorem 3).  J_S from scripts/li_pl_rig_u.py 149/2000 5/67 400000 800.
JS = Fr('0.1204209') + U7
V1 = 1 - 2 * (I3 + JS) - Fr(3, 2) * Q - 2 * M5 - 15 * M6
print('tau in [149/2000, 5/67]: tier-1 value (superset J) >= %.6f' % float(V1))
