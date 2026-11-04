# How to check every number

Every program is in [scripts/](scripts/). They need only Python 3.9 or later and its standard library: nothing to
install. Run them from the repository's top folder. I ran each of them once, exactly as listed, with
`python3 -I -B` from an empty folder, on a laptop (Python 3.9) that was busy with other jobs at the time; the times
below are from that run, and each run used under 40 MB of memory. Every output matched the earlier runs made while
the paper was written, digit for digit. The full outputs are in [outputs/](outputs/).

Two kinds of checks are here.

- **Needed by the proofs** (sections 1 and 2): the decimal value of 1 − 24 I₅ and the explicit constants of
  Theorem M. These use exact rational arithmetic and rigorous error bounds.
- **Tests only** (sections 3 to 7): computer tests of Lemmas G and P, of the impostor and of integers with a repeated prime factor. The proofs in the paper
  do not use them. They were made to catch mistakes, and a control run shows they can.

Section 8 lists the numbers in the paper that these programs do not reproduce. Section 9 holds both kinds of check
for Section 13 of the paper (Li's primes x³ + 2y³).

## 1. The value of 1 − 24 I₅ (paper, Section 11.1)

**The rigorous enclosure.**

```
python3 scripts/v5_rig_sk.py 1/4 1/3 1e-11 6
```

Output (57 s):

```
theta=1/4, T=1/3: 7 vertices, 3 simplices, triangulation volume 83/179159040 = 4.632755344078646e-07
GM rule s=6 (degree 13), 462 nodes, sum|w| = 165.516; max error on monomials of degree <= 13: 0.0
pieces 70; V5 in [0.001516563990924, 0.001516563997996]; 1 - 24 V5 in [0.963602464048102, 0.963602464217826]  (width 1.70e-10, 56.5 s)
```

How it works: the region R₅ is a polytope in four coordinates. The program finds its vertices exactly, cuts it into
simplices, and integrates 1/(x₁⋯x₅) on each simplex with a Grundmann–Möller rule that is exact for polynomials of
degree up to 13 (the program tests this on every monomial: "max error 0.0"). The remainder is bounded by a Taylor
majorant whose radius is rounded upward. Simplices are cut in half until the bound is small. All arithmetic is in
exact fractions; the two ends are printed to 15 decimals.

**Two floating-point values, by separate programs.**

```
python3 scripts/v5_sk.py 1/4 1/3
```

Output (under 1 s): `theta=1/4, T=1/3, n=20: V5 = 0.001516563994460, 1 - 24 V5 = 0.963602464132964`
(nested Gauss–Legendre quadrature with every break-point of the integrand split out).

`python3 scripts/consts_I5_omega.py` (section 2) computes the same integral a third way, with orders 10, 16, 24 and
32, and gets 0.963602464132964 at every order, inside the enclosure.

**The fixed-margin values of the Remark in Section 10.** The same program with Merikoski's ranges at a fixed margin:

```
python3 scripts/v5_rig_sk.py 251/1000 997/3000 1e-11 6
python3 scripts/v5_rig_sk.py 2501/10000 9997/30000 1e-11 6
```

Last lines of the outputs (82 s and 92 s):

```
pieces 127; V5 in [0.001622417845960, 0.001622417851841]; 1 - 24 V5 in [0.961061971555812, 0.961061971696970]  (width 1.41e-10, 81.8 s)
pieces 113; V5 in [0.001526910063543, 0.001526910070186]; 1 - 24 V5 in [0.963354158315542, 0.963354158474963]  (width 1.59e-10, 91.5 s)
```

These are the margins η = 1/1000 and η = 1/10000; both values are below 0.963602464..., as the Remark says.

## 2. The explicit constants of Theorem M (paper, Sections 8 and 11.2)

```
python3 scripts/constants.py
```

Output (under 1 s):

```
1/nu^2 at eta = 1e-4: 144.69369630658088
M-hat = 1248.2558956250414  P-hat = 1620.6579280248538  A = 8169063.770316442  A <= 8.17e6: True
positive part bound 1 + C(12,2) + C(12,4) + 5 C(12,5) = 4522
negative part bound 12 + 3 C(12,3) = 672
max of omega on [2,3]: 1/t = 0.567143290409784 at u = 2.7632228343518968 ; below w0 = 0.5672: True
c(1e-09) >= 0.955433400
c(1e-10) >= 0.962785558
c(1e-11) >= 0.963520773
13 nu > 1 + eta: True
```

So the slope is A = 8,169,063.77... ≤ 8.17·10⁶, the counts are 4522 and 672 (the patch weight is K = 4523), and the
maximum of Buchstab's function ω on [2, 3] is 0.5671433... (from the closed form). The values c(η) are the lower
end of the enclosure minus Aη; the paper rounds them down to six digits.

**A second program**, written separately, recomputes all of this and the value of section 1:

```
python3 scripts/consts_I5_omega.py
```

Output (under 1 s):

```
I5 Gauss-Legendre n=10: 0.001516563994460   1-24*I5 = 0.963602464132964   (0.0s)
I5 Gauss-Legendre n=16: 0.001516563994460   1-24*I5 = 0.963602464132964   (0.0s)
I5 Gauss-Legendre n=24: 0.001516563994460   1-24*I5 = 0.963602464132964   (0.1s)
I5 Gauss-Legendre n=32: 0.001516563994460   1-24*I5 = 0.963602464132964   (0.2s)
the enclosure [0.963602464048102, 0.963602464217826] of v5_rig_sk.py contains this float value: True
omega max on [2,3]: 0.5671433; on [3,4]: 0.5643824; on [4,12]: 0.5615217; omega(12) = 0.5614595; e^-gamma = 0.5614595
t log t = 1 at t = 1.763222834352; max on [2,3] = 1/t = 0.567143290410
1/nu^2 = 144.69369631; Mhat = 1248.255896; Phat = 1620.657928; positive part 4522; negative part 672; K = 4523; A = 8169063.7703; A <= 8.17e6: True
c(1e-09) >= 0.955433400
c(1e-10) >= 0.962785558
c(1e-11) >= 0.963520773
13 nu > 1 + eta at eta = 1e-4: True; 6*eta < 1/12: True
total 0.3s
```

The maxima of ω on [3, 4) and [4, 12] (0.5643824 and 0.5615217) come from a numerical solution of the delay
equation and are floating-point values; the paper uses the published bound of Heath-Brown and Jia there.

## 3. Lemma G: exact cancellation at the limit point (tests only; paper, Section 11.3)

For a denominator N (coprime to 6), the program lists every vector with parts in (1/N)ℤ in the set of invisible
shapes and evaluates the score of the sieve g** exactly. The claim is that the only values are 0 and −24, with −24
exactly on the five-part vectors with all parts below 1/4.

```
python3 scripts/lattice_GP.py G 1009
```

| N | vectors | value −24 | value 0 | failures | time |
|---|---|---|---|---|---|
| 301 | 18,108 | 4,997 | 13,111 | 0 | 0.4 s |
| 421 | 53,208 | 17,745 | 35,463 | 0 | 1.2 s |
| 601 | 176,550 | 69,551 | 106,999 | 0 | 4.1 s |
| 1009 | 1,105,636 | 522,501 | 583,135 | 0 | 31 s |
| 1201 | 2,095,645 | 1,034,894 | 1,060,751 | 0 | 70 s |
| total | 3,449,147 | | | 0 | |

## 4. Lemma P: the patch for Merikoski's margin (tests only; paper, Section 11.3)

For a margin η, a denominator N and a total S/N slightly above 1, the program lists every lattice vector with parts
at least ν and no proper subsum in Merikoski's Type II window [θ, T], and checks both parts of Lemma P: (a) away
from the walls the patched score equals the limit score (0 or −24); (b) near the walls the score minus the patch
is never positive, with the proof's patch weight K = 4523 and also with K = 5.

**First program** (enumerates with `itertools`):

```
python3 scripts/check_P_above1.py 1/360 720 722 5
```

| η | N | S | vectors | near the walls | (a) failures | (b) failures, K = 4523 and K = 5 | time |
|---|---|---|---|---|---|---|---|
| 1/360 | 720 | 721 | 429,695 | 281,440 | 0 | 0, 0 | 39 s |
| 1/360 | 720 | 722 | 434,591 | 293,102 | 0 | 0, 0 | 34 s |
| 1/480 | 960 | 961 | 1,123,252 | 635,776 | 0 | 0, 0 | see below |
| 1/480 | 960 | 962 | 1,132,550 | 663,533 | 0 | 0, 0 | 108 s |

The 1/480 runs take close to two minutes on a busy laptop: on mine the S = 961 run went past my two-minute limit and
was stopped, so I ran it again on a Linux machine with Python 3.13, where it took 155 s and printed the counts in the
table (the same counts as an earlier run on the same laptop, which took 79 s). A later rerun on the same laptop
finished in 111 s, with the same counts. On a third, busier occasion both 1/480 runs of this program went past two
minutes on the laptop; on the Linux machine they then took 146 s (S = 961) and 148 s (S = 962) and printed the same
counts.

**The control.** Remove the weight +5 that the sieve puts on five small parts; the test must then fail.

```
python3 scripts/check_P_above1.py 1/360 720 721 5 no5
```

Output (34 s): `(a) non-near-degenerate: 148255 (...); failures: 749 [((81, 83, 83, 83, 83, 308), True, -5, -5, 0), ...]`.
All 749 failures have value −5 where 0 is required: the test sees a wrong weight.

**Second program** (depth-first search pruned by subset sums, written separately from the first):

```
python3 scripts/lattice_GP.py P 1/360 720 722 5
python3 scripts/lattice_GP.py P5 1/360 720 721 5      # the control
```

| η | N | S | vectors | near the walls | away from walls (value −24 / 0) | failures (a), (b) with K = 4523, (b) with K = 5 | time |
|---|---|---|---|---|---|---|---|
| 1/360 | 720 | 720 | 424,781 | 269,211 | 155,570 (82,489 / 73,081) | 0, 0, 0 | 21 s |
| 1/360 | 720 | 721 | 429,695 | 281,440 | 148,255 (78,848 / 69,407) | 0, 0, 0 | 21 s |
| 1/360 | 720 | 722 | 434,591 | 293,102 | 141,489 (75,419 / 66,070) | 0, 0, 0 | 22 s |
| 1/480 | 960 | 960 | 1,113,870 | 606,832 | 507,038 (290,360 / 216,678) | 0, 0, 0 | 63 s |
| 1/480 | 960 | 961 | 1,123,252 | 635,776 | 487,476 (280,929 / 206,547) | 0, 0, 0 | 66 s |
| 1/480 | 960 | 962 | 1,132,550 | 663,533 | 469,017 (271,905 / 197,112) | 0, 0, 0 | 66 s |
| total | | | 4,658,739 | | | 0 | |

The two programs agree on every count where both were run. The control with this program
(`lattice_GP.py P5 1/360 720 721 5`, 18 s) also reports 749 failures, all with value −5 where 0 is required.

## 5. Lemma P at a realistic margin, random exact points (tests only)

At η = 10⁻⁴, the programs build random vectors near the walls (from coarse lattices, perturbed, then rescaled to a
random total in [1, 1 + η]), keep those with no subsum in the window, and check Lemma P in exact integer arithmetic.

```
python3 scripts/random_P.py 1 1500000
python3 scripts/random_P.py 2 1500000
python3 scripts/random_P_R5.py 3 1000000
```

| run | trials | kept | away from walls (value −24 / 0) | near walls | failures | time |
|---|---|---|---|---|---|---|
| random_P, seed 1 | 1,500,000 | 155,247 | 112,636 (130 / 112,506) | 42,611 | 0 | 20 s |
| random_P, seed 2 | 1,500,000 | 155,163 | 112,654 (121 / 112,533) | 42,509 | 0 | 20 s |
| random_P_R5, seed 3 | 1,000,000 | 147,714 | 137,231 (15,555 / 121,676) | 10,483 | 0 | 11 s |
| total | | 458,124 | | | 0 | |

`random_P_R5.py` starts from coarser lattices so that it hits the five-prime shape often.

## 6. The impostor never goes below −1 (paper, Section 10.2)

```
python3 scripts/fixed_eps_fake.py 0
```

Output (under 1 s):

```
eps0 = 0: theta = 0.250000, T = 0.333333
  C shapes: sup 2 alpha I_full <= 0.399122 (cell alpha in [0.5829, 0.5833])  -> f >= -0.399122
  E shapes: t0 = 0.333333, sigma = 1.000000, p >= 0.222222 -> f >= -0.565562
OK: f5 >= -1 on every coagulation shape for all 0 < eps <= eps0  [enclosure, padded float]
```

These are floating-point upper sums padded outward by a relative 10⁻⁹. The paper proves the same two bounds by hand
(6/7 log 3 < 0.942 for the shape {3,1,1}, and (½ log 9/2)² < 0.566 for the shape {2,2,1}), so the proof does not
need this program. With a positive margin, for example `python3 scripts/fixed_eps_fake.py 1/1000`, it checks the
bound at Merikoski's ranges for every margin up to the given one (0.414212 and 0.594728 at 1/1000); this is the
numerical support for the fixed-margin remark, whose bound is not written out by hand.

## 7. Integers with a repeated prime factor (tests only; paper, Remarks in Section 9 and Section 11.3)

For an integer with a repeated prime factor, such as p²q, the score of a sieve sums over the divisors of the integer,
each once, and this can differ from the sum over the parts of its shape. The paper's exact-limit identity (in Ford
and Maynard's model) needs these integers to be harmless. This program, written separately from the others, lists
every invisible lattice shape with a repeated part and computes the divisor sum of g** at the limit point.

```
python3 scripts/repeated_parts_gss.py 1009
```

| N | invisible shapes | with a repeated part | divisor sum > 0 | of these, with no repeated part y with 2y ≤ 3/4 | time |
|---|---|---|---|---|---|
| 301 | 18,108 | 4,531 | 374 | 0 | 0.3 s |
| 421 | 53,208 | 11,648 | 1,255 | 0 | 0.9 s |
| 601 | 176,550 | 33,458 | 5,099 | 0 | 3.1 s |
| 1009 | 1,105,636 | 162,183 | 38,073 | 0 | 33 s |

The counts of invisible shapes equal those of `lattice_GP.py G` in section 3. The divisor sum is positive on some
shapes, but on every one of them some repeated part y has 2y ≤ 3/4. For such an integer the square p² of the
repeated prime is at most X^(3/4), inside the Type I range, and the Type I estimate for the moduli p² makes these
integers negligible. That last step is argued in the paper, not written out; Theorem 1 does not use any of this.

## 8. Numbers in the paper that these programs do not reproduce

- The Monte Carlo estimate I₅ = 1.5142·10⁻³ ± 3.8·10⁻⁶ (Section 11.1): an independent sanity check, not shipped.
- The rigorous upper Riemann sum 0.404 for the shape {3,1,1}, and the true maximum of about 0.31 (Sections 10.2
  and 11.4): from other programs, not shipped; the hand bound 0.942 is what the proof uses.
- Section 12 (Merikoski's second theorem): the linear-programming sieve with value about 0.9955 and the shape
  counts; not shipped, and no claim of the paper depends on them.
- Section 13: the floating-point estimate of about 0.80 for the best constant, and the grid tests made with the
  lattice-shape program; not shipped, and no claim of the paper depends on them (section 9).

## 9. Section 13: Li's primes x³ + 2y³ (paper, Section 13.5)

The programs for Section 13 are in [scripts/](scripts/) (the ones the proofs use) and in
[scripts/li-checks/](scripts/li-checks/) (programs written separately by two AI checking agents, which share no code
with the first ones). The outputs are in [outputs/](outputs/) and [outputs/li-checks/](outputs/li-checks/). I reran
the faster ones on 29 October 2026 from the copies in this repository: every number agreed with the earlier runs
([outputs/li_rerun_2026-10-29.txt](outputs/li_rerun_2026-10-29.txt)).

**Needed by the proof of Theorem 3** (bounds on integrals; uniform for τ in [149/2000, 5/67]):

| what | command | output |
|---|---|---|
| I₃, the superset J, and Q′: upper Riemann sums, every value inflated by a relative 10⁻⁹ | `python3 scripts/li_pl_rig_u.py 149/2000 5/67 400000 800` (under a second) | I₃ ≤ 0.0125845, J ≤ 0.1204209, Q′ ≤ 0.0025711 ([outputs/li_uniform_0745.txt](outputs/li_uniform_0745.txt)) |
| J_H, the two-piece set of Lemma L2 | `python3 scripts/li_J_exact_u.py 149/2000 5/67 100000` (21 s) | J_H ≤ 0.1026734 |
| μ₅ and μ₆, exact rational box covers | `python3 scripts/bb_measure.py 5 149/2000 5/67 1/512` (about 100 s) and `python3 scripts/bb_measure.py 6 149/2000 5/67 1/256` (14 s) | μ₅ ≤ 7.555967·10⁻⁴, μ₆ ≤ 2.213566·10⁻⁵ |
| Theorem 3, the combination in exact fractions | `python3 scripts/li_pl_combine3.py` | ≥ 0.763784 and ≥ 0.728289 (simpler version) |
| Lemma L1(vi): no vector with 7, 8 or 9 parts, for any τ in [0, 5/67] | `python3 scripts/bb.py 7 0 5/67` (also 8 and 9; under a second each) | EMPTY in 1143, 549 and 339 boxes |

The same box covers at the single points τ = 1/14, 1/17, 1/20 (the Remark after Theorem 3) are in
[outputs/li_measure_other_g.txt](outputs/li_measure_other_g.txt); those three values have not been recomputed by a
second program.

**The checking agents' own computation** ([scripts/li-checks/](scripts/li-checks/)):

| what | command | output |
|---|---|---|
| strip integrator for I₃, J_H and J | `python3 scripts/li-checks/strips.py 5/67 100000` | [outputs/li-checks/strips.txt](outputs/li-checks/strips.txt) |
| exact branch-and-bound for μ₅, μ₆, and Q′ | `python3 scripts/li-checks/bbcheck.py measure 5 149/2000 5/67 1/512` and the like; Q′ in nine slices with `run_qprime.sh` (about an hour on an 8-core machine) | [bb_measure_uniform.txt](outputs/li-checks/bb_measure_uniform.txt), [q_prime_1_4096.txt](outputs/li-checks/q_prime_1_4096.txt) |
| the combination | `python3 scripts/li-checks/combine.py 47117973558670062/18446744073709551616` | ≥ 0.763799 and ≥ 0.728289 ([combine_q4096.txt](outputs/li-checks/combine_q4096.txt)) |
| a Monte Carlo value of the sieve (floating point, not a proof) | `python3 scripts/li-checks/value_mc.py 5/67 2000000 <seed>` and `python3 scripts/li-checks/model_check.py value 5/67 40000 2000000 12` | about 0.765 and 0.730 ([value_5_67.txt](outputs/li-checks/value_5_67.txt), [value_mc_5_67_2e6.txt](outputs/li-checks/value_mc_5_67_2e6.txt)) |
| the sign of the score on exact integer grids (tests only) | `python3 scripts/li-checks/model_check.py grid 5/67 268 9` (and four more τ) | never positive ([grid_5_67_268.txt](outputs/li-checks/grid_5_67_268.txt), [grid_more.txt](outputs/li-checks/grid_more.txt)) |
| Lemma L2 against random fragmentations (tests only) | `python3 scripts/li-checks/model_check.py frag 5/67 20000 5` | [frag_5_67.txt](outputs/li-checks/frag_5_67.txt) |
| the score near the shell \|v\| = 1 + e (tests only) | `python3 scripts/li-checks/shell_check.py 5/67 0.002 300000 3` | [shell_check.txt](outputs/li-checks/shell_check.txt) |
| short vectors of the lattices L_P in Claim L, step 5 (tests only) | `python3 scripts/li-checks/b3_lattice.py 300000` | [b3_lattice.txt](outputs/li-checks/b3_lattice.txt) |
| the parameter facts of Section 13.2 and the lattice example 1025³ + 2·2032³ = 133631² | `python3 scripts/li-checks/params_check.py` | [params_check.txt](outputs/li-checks/params_check.txt) |

**Li's losses** (for the note in Section 13.1). Two programs, each written from Li's integrals separately:
`python3 scripts/li-checks/li_units.py` ([li_units.txt](outputs/li-checks/li_units.txt)) and
`python3 scripts/li-checks/li_consts.py 5/67 3000000 2` ([li_consts_5_67_3e6.txt](outputs/li-checks/li_consts_5_67_3e6.txt);
`li_consts.py scan` for other τ). Both give c₃ = −0.18612 and c₅ = −0.18772 in Li's unit σ₀η²XY/log X, which is
three times the expected count. Some of the other losses use a Monte Carlo step and are printed with their error.

The grid tests of Section 13.5 that use Ford and Maynard's lattice-shape linear program, and the floating-point
estimate of about 0.80 for the best constant, come from a larger program that is not in this repository; no claim of
the paper depends on them.

## Running everything

A plain loop does it; each line is one of the commands above. From the repository's top folder, in bash (on a
Mac, whose default shell is zsh, type `bash` first; zsh does not split `scripts/$c` into a command and its
arguments):

```
for c in "constants.py" "consts_I5_omega.py" "fixed_eps_fake.py 0" "v5_sk.py 1/4 1/3" \
         "v5_rig_sk.py 1/4 1/3 1e-11 6" "random_P.py 1 1500000" "random_P.py 2 1500000" \
         "random_P_R5.py 3 1000000" "check_P_above1.py 1/360 720 721 5" "check_P_above1.py 1/360 720 722 5" \
         "check_P_above1.py 1/360 720 721 5 no5" "lattice_GP.py G 1009" "lattice_GP.py P 1/360 720 722 5" \
         "repeated_parts_gss.py 1009"; do
  echo "== $c"; python3 -I -B scripts/$c
done
```
