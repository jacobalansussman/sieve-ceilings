#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Claim L, step 5 (paper, Section 13.4): shortest vector of the lattice L_P = {(x, y) in Z^2 : P^2 | x + y*2^(1/3)} for first-degree
primes P of Q(2^(1/3)) (P^2 | x + y cbrt2  <=>  x == -R y mod p^2, R the Hensel lift of a root of r^3 = 2 mod p).

An earlier draft of this step counted A-points with P^2 | (x + y cbrt2) as << XY/p^2 + X/p + 1, which needs
lambda_1(L_P) >> p.  The provable bound is lambda_1 >= (p^2/3)^(1/3), since a nonzero lattice vector has
p^2 | x^3 + 2y^3 != 0; step 5 in the paper works with this weaker bound.  This script measures lambda_1 / p and
lambda_1 / p^(2/3) over a range of primes.
Usage: python3 -I b3_lattice.py <pmax>
"""
import sys, math


def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def gauss_reduce(u, v):
    def n2(w):
        return w[0] * w[0] + w[1] * w[1]
    if n2(u) > n2(v):
        u, v = v, u
    while True:
        m = round((u[0] * v[0] + u[1] * v[1]) / n2(u))
        v = (v[0] - m * u[0], v[1] - m * u[1])
        if n2(v) >= n2(u):
            return u
        u, v = v, u


def main():
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    worst_p = (10.0, None); worst_23 = (10.0, None); n = 0; below = 0
    for p in primes_upto(pmax):
        if p < 5:
            continue
        roots = [r for r in range(p) if (r * r * r - 2) % p == 0] if p < 2000 else None
        if roots is None:
            # find roots via pow for p == 2 mod 3 (unique root) or brute force on a sample otherwise
            if p % 3 == 2:
                roots = [pow(2, (2 * p - 1) // 3, p)]
            else:
                continue  # skip p == 1 mod 3 above 2000 (brute force too slow); enough data from the rest
        q = p * p
        for r in roots:
            # Hensel lift to mod p^2
            R = (r - (r ** 3 - 2) * pow(3 * r * r, -1, q)) % q
            assert (R ** 3 - 2) % q == 0
            u = gauss_reduce((q, 0), ((-R) % q, 1))
            lam = math.hypot(*u)
            n += 1
            assert (u[0] ** 3 + 2 * u[1] ** 3) % q == 0 and (u[0], u[1]) != (0, 0)
            if lam / p < worst_p[0]:
                worst_p = (lam / p, (p, r, u))
            if lam / p ** (2 / 3) < worst_23[0]:
                worst_23 = (lam / p ** (2 / 3), (p, r, u))
            if lam < p / 10:
                below += 1
    print(f"lattices tested: {n} (primes 5..{pmax}; p == 1 mod 3 only below 2000)")
    print(f"min lambda_1/p = {worst_p[0]:.5f} at (p, r, shortest vector) = {worst_p[1]}")
    print(f"min lambda_1/p^(2/3) = {worst_23[0]:.5f} at {worst_23[1]}   (provable lower bound 3^(-1/3) = {3 ** (-1/3):.5f} in max-norm)")
    print(f"number with lambda_1 < p/10: {below}")


if __name__ == "__main__":
    main()
