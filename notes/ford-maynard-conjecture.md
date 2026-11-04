# The Ford–Maynard conjecture, proved exactly on several regions

Jacob Sussman

This note states the regions of parameters where I could prove Ford and Maynard's Section 6 conjecture exactly,
with the status of each statement (on one region one step is still open; see below). It is background for the
paper in this repository: the ceiling 0.963602464... for Merikoski's estimates came out of the next step of the same
work (see [HISTORY.md](../HISTORY.md)).

**Status of this note as a whole.** Each statement below except Corollary 8 was proved in writing and then
re-derived line by line by an independent checking agent, which also rechecked it with programs of its own
(Corollary 8 combines checked steps and was not checked separately). The written proofs, the checking agents'
verdicts and their programs are in my method repository, in
[periodic-table-of-obstructions/proofs/ford-maynard-regions](https://github.com/jacobalansussman/periodic-table-of-obstructions/tree/main/proofs/ford-maynard-regions). No
human expert has read any of it yet. The statements about C⁻ are statements about real sequences. For integers
with a repeated prime factor (such as p²q), Ford and Maynard's passage from shapes to sequences needs a separate
check. It holds for Theorem 1. It is open for Theorems 2 and 3, see below, and it has not yet been done for
Theorems 6–12 (nor for the C⁺ half of Theorem 13, which uses Theorem 11).

## In plain words

Take a list of numbers that passes two standard tests, Type I and Type II, against a model list whose primes you
know. How few primes can it contain? Ford and Maynard call the answer **C⁻(γ, θ, ν)**: γ is the Type I range and
[θ, θ + ν] the Type II range (as powers of x). **C⁺** is the same question from above: how many primes it can
contain at most.

A **sieve** proves a lower bound for C⁻. A **fake list** (an impostor) that passes both tests but has few primes
proves an upper bound. When the two meet, C⁻ is known exactly.

Ford and Maynard's own fakes are of a simple kind: they leave alone every number with a divisor in the Type II
range, so they pass the Type II test for free. In their Section 6 they conjecture that fakes of this simple kind
already reach the worst case. They proved this themselves on two one-parameter families. I prove it on open two-
and three-dimensional regions, for C⁻ and, on two regions, for C⁺ as well.

The detective picture: the simple fakes are impostors that never go near the one clue (Type II) that could catch
them. The conjecture says the cleverest impostors are of this kind. On the regions below it is true (with the one open
step noted above).

## Notation

C⁻_II and C⁺_II are the same constants computed over the simple ("Type-II-trivial") fakes only; C⁻_F and C⁺_F over
Ford and Maynard's construction class. Always C⁻ ≤ C⁻_II ≤ C⁻_F and C⁺_F ≤ C⁺_II ≤ C⁺, so a sieve and a fake from
their class with the same value prove the conjecture at that point. A fake is described by a function f of the
prime-factor sizes (its shape); f(1) is its value on the primes, and f ≥ −1 keeps the fake non-negative. Write
c = 1 − γ and

- I₃(γ, ν) = ∬ dβ₁ dβ₂ / (β₁ β₂ β₃) over ν ≤ β₁ ≤ β₂ ≤ β₃ ≤ 1 − γ, β₁ + β₂ + β₃ = 1 (the weight of the
  three-prime numbers whose primes all lie between x^ν and x^(1−γ));
- J*(γ, ν) = ∬ dβ₁ dβ₂ / (β₁ β₂ (1 − β₁ − β₂)) over ν < β₁ ≤ β₂ < c, max(c, 2γ − 1) ≤ β₁ + β₂ < 1/2;
- V(θ) = 1 − 2 ∫ from 1/2 to 2θ of log(θ/(s − θ)) ds / (s(1 − s)), the value of Ford and Maynard's Theorem 2.6
  (V(2/7) = 0.9214823755).

## The statements

Status labels: **proved** (written proof, re-derived by an independent checking agent); **proved, with a fix** (the
checking agent supplied a one- or two-line repair; no statement changed); **checked by computer** (the proof ends in
finitely many inequalities checked by exact or interval arithmetic); **open**. The written proofs behind these
labels are in the method repository (see the status paragraph above).

### On the plane θ = 0, lower constant C⁻

| statement | region | value | status |
|---|---|---|---|
| Theorem 1 (three-prime region) | 1/2 ≤ γ < 1, ν ≥ 1/4 | C⁻ = C⁻_II = C⁻_F = 1 − 2I₃(γ, ν); the extremal fake in Ford and Maynard's class is unique: −1 on the three-prime numbers | **proved, with a fix** (one line: the fake must satisfy f ≥ −1 at the vector (1), true since I₃ ≤ 0.1472) |
| Theorem 2 (four-prime region; a new value) | 1/5 ≤ ν < 1/4, 1/2 ≤ γ ≤ 3ν | C⁻ = C⁻_II = C⁻_F = 1 − 2I₃ − 2J*; new sieve, and a new fake built from a Volterra equation | **proved, with fixes**, for shapes; every case analysis also **checked by computer** over the whole region; **one step open for real sequences** (integers with a repeated prime factor: a repair covers every case found on two fine grids, not yet every case) |
| Theorem 3 (lower bound, and a break at ν = 1/4) | 1/5 ≤ ν < 1/4, 1/2 ≤ γ < 1 | C⁻ ≥ 1 − 2I₃ − 2J*; on part of the region the three-prime formula fails | **proved** for shapes (the break: **proved, with a fix**); the lower bound has the same **open step for real sequences** as Theorem 2 |
| Theorem 4 (below γ = 1/2) | γ < 1/2, and θ + ν < γ or γ < min(θ, 1 − θ − ν) | C⁻ = C⁻_II = 0 | **proved**; the sequence is Ford and Maynard's own (their Theorem 4.16); only the Type II check is new |
| Corollary 5 (the plane put together) | 1/5 ≤ ν < 1/3 | C⁻ = C⁻_II at every γ in (ν, 1), except on the strip 3ν < γ < 3/4 with ν < 1/4 | **proved**; for ν < 1/4 it uses Theorem 2, so the same step is **open for real sequences** there |

Examples of the new value of Theorem 2: 0.6396332663 at (γ, θ, ν) = (3/5, 0, 1/5), 0.7818499871 at (3/5, 0, 9/40),
0.4294882685 at (11/20, 0, 1/5) (**numerical** evaluations of the closed form, 12 digits, by three programs).

### On the plane γ = 1 − θ, lower constant C⁻ (where the classical applications sit)

| statement | region | value | status |
|---|---|---|---|
| Theorem 6 (a strip, with "if and only if") | 1/4 < θ ≤ 2/7, 2/5 − θ ≤ ν ≤ 1 − 3θ | C⁻ = C⁻_II = C⁻_F = V(θ), and C⁻ = V(θ) holds *only* on this range of ν | **proved, with a fix** (one added line in the "below" part) |
| Theorem 7 and Corollary 8 (a three-dimensional region) | 1/4 < θ ≤ 2/7, 2/5 − θ ≤ ν ≤ 1 − 3θ, 1 − θ − ν ≤ γ ≤ 1 − θ | C⁻ = C⁻_II = C⁻_F = V(θ); every extremal fake equals −1 on an explicit forced set | Theorem 7: **proved**, case analysis **checked by computer**; Corollary 8 (the extra slab 2/5 − θ ≤ ν < θ/2): **proved** by combining checked steps, not checked separately |

What Theorem 6 says in words: Ford and Maynard's Theorem 2.6 uses the widest useful Type II range, ν = 1 − 3θ.
Shrinking that range costs nothing until θ + ν reaches 2/5, and the worst fake is still theirs. Both edges are sharp.

### On the plane θ = 0, upper constant C⁺ (the box 1/2 ≤ γ < 2/3, 1/4 ≤ ν < 1/3)

| statement | value | status |
|---|---|---|
| Theorem 9 (a sloped sieve) | an upper bound V* for C⁺, with the best slope fixed by one equation | **proved** (found independently twice) |
| Theorem 10 (equality and complete mixability) | C⁺ = C⁺_II = C⁺_F = V* when one explicit probability density is "completely mixable" (three random numbers with this law can have a constant sum), and only then | "if": **proved**; "only if": **proved**, checked by hand |
| Theorem 11 (two regions) | C⁺ = C⁺_II = C⁺_F = V* on 1/2 ≤ γ ≤ 2ν and on (1 + ν)/2 ≤ γ < 2/3 (and a thin strip), by a published mixability theorem of Wang and Wang; for example C⁺(1/2, 0, 1/4) = 1.5350611832028416770... | **proved** |
| Theorem 12 (48 points in the middle region) | the same equality at 48 points, including C⁺(3/5, 0, 1/4) = 1.3914130105564241846... | **checked by computer** (43 points found by one program and rechecked by the checking agent's own interval program; 5 more found by the checking agent and rechecked with a copy of the first program) |
| Theorem 13 (both halves at once) | for θ = 0, 1/4 ≤ ν < 1/3 and 1/2 ≤ γ ≤ 2ν or (1 + ν)/2 ≤ γ < 2/3: both C⁻ and C⁺ are given by the simple fakes, in closed form | **proved** (Theorem 1 plus Theorem 11) |

Theorem 10 links the extremal fakes of a sieve problem to complete mixability, a notion from probability and risk
theory. As far as I could find, this link is new.

### Windows (not exact)

- (γ, θ, ν) = (5/7, 2/7, 5/28): 0.947425063 ≤ C⁻ ≤ 0.948214403 (width 7.89·10⁻⁴; rigorous bounds). **Open.**
- (5/8, 0, 1/5) and (13/20, 0, 1/5): the proved lower bound and computed fakes agree to within 5.7·10⁻⁵. **Open.**

## What is open

- C⁻ on the strip θ = 0, 1/5 ≤ ν < 1/4, 3ν < γ < 3/4 (only the lower bound is proved).
- The plane γ = 1 − θ below θ + ν = 2/5 (C⁻ < V(θ) is proved, the value is not known) and for θ > 2/7.
- θ > 0 off the plane γ = 1 − θ, and C⁺ outside the box.
- C⁺ in the rest of the middle region 2ν < γ < (1 + ν)/2 (6 of the 52 points of a 0.01 grid are not covered).
- The repeated-prime step for Theorems 2 and 3 (a finite case analysis), and the same check for Theorems 6–12.
- Nothing found points to a counterexample to the conjecture.

## How new is this

- Theorem 1 carries Ford and Maynard's proof of their Theorem 2.7(a) from γ = 1/2 to an open box; a careful reader
  of their paper could do it. Theorem 4 uses their own sequence.
- For C⁻ alone, Theorem 7's constancy in γ is already Ford and Maynard's equation (4.4), and the upper bound in
  Theorem 6 is one line from their Proposition 4.10.
- New, as far as I could find: the four-prime value of Theorem 2, the "if and only if" of Theorem 6, the forced sets,
  the C⁺ values for ν < 1/3 and the link with complete mixability.
- A literature search found two papers citing Ford and Maynard's preprint; neither addresses the
  conjecture, an exact C⁻ outside their families, or C⁺. Ford's talk slides announce exact values on the line
  ν = 1 − 3θ for 2/7 ≤ θ ≤ 3/10 as future work.

## How this was done

I did this work with the help of AI agents (Anthropic's Claude), as described in the README. For each statement,
one agent found and wrote the proof, and a separate checking agent tried to break it. I chose the questions and
directed the work. No person has read it yet.

## Credits

- **Kevin Ford and James Maynard**: the framework, the conjecture, and every theorem of theirs used here (the sieve
  theorem 7.3, the slackness criterion 7.4, the construction theorems 6.3 and 6.4, their exact cases 2.6 and 2.7, their
  Theorem 4.16, Proposition 4.10, equation (4.4) and identity (7.2)).
- **Bin Wang and Ruodu Wang**, and **Giovanni Puccetti, Bin Wang and Ruodu Wang**: the complete-mixability theorems
  that settle the C⁺ side.
- **Giovanni Puccetti and Ludger Rüschendorf**: the rearrangement algorithm, used only as a floating-point check.

## Sources

- K. Ford and J. Maynard, *On the theory of prime-producing sieves*, arXiv:2407.14368v1 (2024).
- B. Wang and R. Wang, *The complete mixability and convex minimization problems with monotone marginal densities*,
  J. Multivariate Anal. 102 (2011), 1344–1360.
- B. Wang and R. Wang, *Joint mixability*, Math. Oper. Res. 41 (2016), no. 3, 808–826.
- G. Puccetti, B. Wang and R. Wang, *Advances in complete mixability*, J. Appl. Probab. 49 (2012), 430–440.
- G. Puccetti and L. Rüschendorf, *Computation of sharp bounds on the distribution of a function of dependent
  risks*, J. Comput. Appl. Math. 236 (2012), no. 7, 1833–1840.
- Runbo Li, arXiv:2504.13195 (2025), and S. Drappeau and A. Mounier, arXiv:2606.30428 (2026): the two citing papers
  found on 28 October 2026.
- K. Ford, *Toward a theory of prime producing sieves*, talk slides (RHB70), 12 July 2023.
- The classification work was done on the night of 27 to 28 October 2026 and finished at 00:51 Eastern time.
