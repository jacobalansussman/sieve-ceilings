# Sharp constants from Ford–Maynard sieve theory: primes of the form x² + (y² + 1)² and x³ + 2y³

Jacob Sussman

In 2021 Jori Merikoski proved that infinitely many primes can be written as x² + (y² + 1)². The proof shows that at
least **60%** of the primes one would expect are really there (counted with Merikoski's weights; see below). I show that the
same estimates Merikoski proved give at least **96.36%**, and that 96.36% is the most that estimates of this kind can give
(proved in Ford and Maynard's model of such estimates). (The expected count comes from a comparison list whose
primes are known: Merikoski's count of representations as a sum of two squares.)

A last section of the paper (Section 13) applies the same method to Xiannan Li's primes x³ + 2y³ in which y is much
smaller than x (y about x^(1−g), for any g below 5/67). There the result is weaker and less complete: in Ford and
Maynard's model, a sieve guarantees at least **0.7637** times the expected count on all of Li's range, a constant I
do not show to be best possible; the step from that model to Li's own estimates is an outline, not a proof (see
"Section 13" below).

The paper: [paper/paper.pdf](paper/paper.pdf) (source: [paper/paper.tex](paper/paper.tex)).

## In plain words

A proof of this kind works like a **detective who is allowed only certain clues**. Merikoski proved two kinds of
clues about the numbers x² + (y² + 1)² of size about X:

- **Type I clues**: for every d up to about X^(3/4), roughly how many of these numbers are multiples of d;
- **Type II clues**: totals over products m × n, where n lies between about X^(1/4) and X^(1/3).

A **sieve** (a careful way of adding and subtracting counts) then turns the clues into a count of primes.
Merikoski's sieve gives at least 60% of the expected number. Merikoski wrote that these lower bounds "have not been
optimized".

What I did has three parts.

1. **A better detective.** I keep exactly Merikoski's clues and change only the sieve. The new sieve proves at
   least 96.36% (precisely: 0.963602464... minus any small amount you like).
2. **An impostor.** An impostor is a fake list of numbers that matches every clue but has fewer primes. If an
   impostor with 96.36% of the primes passes every clue, then no detective who uses only these clues can prove more
   than 96.36%: the clues cannot tell the real list from the fake. I build such an impostor, in Ford and Maynard's
   model of these clues (carrying it over to Merikoski's exact setting is argued, not written out in full). It removes the numbers
   p₁p₂p₃p₄p₅ made of five primes, each smaller than X^(1/4), where any two of the five multiply to more than
   X^(1/3). No product of some of these five primes falls between X^(1/4) and X^(1/3), so the Type II clue cannot
   see the removal. The Type I clue is repaired by small adjustments elsewhere, by a method of Ford and Maynard.
3. **The two meet.** The new sieve gives every number a score. On every number the Type II clue cannot see, the
   plus and minus terms of the score cancel exactly, except on those same five-prime numbers. So the detective's
   loss equals the impostor's shortfall of primes: 24 × I₅ ≈ 3.64% of the expected count, where I₅ is the integral
   below.

**What "ceiling" means.** The ceiling of a set of estimates is the largest constant that any argument using only
those estimates can prove. It is a property of the estimates, not of one proof. An impostor gives an upper bound
for the ceiling; a sieve gives a lower bound; when they meet, the ceiling is known exactly. For Merikoski's
estimates they meet at 0.963602464... Kevin Ford and James Maynard built the framework in which such ceilings can
be computed (2024). Their Table 1 lists Merikoski's estimates but does not compute the constant.

Ford and Maynard's model idealises the clues slightly. The comparison list is all integers, the Type II clue holds
for every choice of bounded weights, and the ranges are exactly X^(3/4) and [X^(1/4), X^(1/3)]. Merikoski's
estimates hold for ranges a little narrower than these, by any small amount η > 0 in the exponent (the margin).

## The result

Let

  I₅ = ∫ dx₁ dx₂ dx₃ dx₄ / (x₁ x₂ x₃ x₄ x₅), over x₁ ≤ x₂ ≤ x₃ ≤ x₄ ≤ x₅ < 1/4, x₁ + x₂ > 1/3, x₁ + ... + x₅ = 1.

Then 1 − 24 I₅ = 0.963602464... (between 0.963602464048102 and 0.963602464217826).

- **Theorem 1 (the lower bound).** For every ε > 0 and all large X, the primes p = a² + (b² + 1)² in (X, 2X],
  counted with Merikoski's weights, number at least (1 − 24 I₅ − ε) times the expected count.
- **Theorem 2 (the ceiling).** In Ford and Maynard's model, no argument that uses only Type I information up to
  X^(3/4) and Type II information for factors between X^(1/4) and X^(1/3) can prove more than 1 − 24 I₅.

Together with a general theorem of Ford and Maynard, these give the exact value: in their model, 0.963602464... is
the limit of what Type I and Type II arguments with Merikoski's ranges can prove.

**"Counted with Merikoski's weights."** Each prime a² + (b² + 1)² is counted 2b times (times a fixed factor). This
is the form in which Merikoski proves the 60%, and the form that sieve works with. It is not a statement about the
unweighted number of such primes.

## Status of each claim

Labels: **proved** (a complete written proof, in the paper); **checked by computer** (a program with exact
arithmetic or rigorous error bounds); **argued** (a written argument that is not complete in every detail);
**numerical** (floating-point evidence, not a proof); **open**.

| claim | status |
|---|---|
| Theorem 1: at least (0.963602464... − ε) times the expected count | **proved**, from Merikoski's Propositions 12 and 25 and Merikoski's statement that coefficients of the form (4.2) are evenly spread out (the Siegel–Walfisz property). Merikoski's paper proves that statement only in sketch; my 96.36% rests on it in exactly the way Merikoski's own 60% does. It also takes the uniformity of the constant in Proposition 12 as Merikoski uses it in that paper's own proof, not as it is stated there. |
| explicit form: at least (0.963602464 − 8.17·10⁶ η − o(1)) times the expected count, when Merikoski's estimates hold with margin η ≤ 10⁻⁴ | **proved**; the constants are **checked by computer** (exact fractions, two separate programs) (the explicit bound is positive only for η < 1.18·10⁻⁷ and above 60% only for η < 4.46·10⁻⁸; the slope 8.17·10⁶ is crude) |
| 1 − 24 I₅ lies in [0.963602464048102, 0.963602464217826] | **checked by computer** (rigorous enclosure in exact rational arithmetic); a second program gives 0.963602464132964 (**numerical**) |
| Theorem 2: the ceiling, in Ford and Maynard's model | **proved**, using Ford and Maynard's Theorems 6.3 and 6.4 and Lemma 5.3 (their paper is an arXiv preprint) |
| in Ford and Maynard's model, 0.963602464... is the exact limit as Merikoski's margin shrinks to 0 | **proved**, from Theorems 1 and 2 and Ford and Maynard's Theorem 7.3, except one step for integers with a repeated prime factor, which is **argued** (lattice tests support it: [CHECKS.md](CHECKS.md), section 7) |
| the impostor also fits Merikoski's exact setting (its comparison sequence, not the constant sequence of the model) | **argued**: the paper sketches this step and does not write it out in full. Theorem 1 does not depend on it. |
| at any one fixed margin, the ceiling is strictly below 0.963602464... | **argued** (one bound is not written out); the two values quoted in the paper are **checked by computer** |
| the score identities (Lemmas G and P) on about 8.1 million lattice vectors and 458,124 random exact vectors | **checked by computer**, 0 failures; these are tests only, the proofs do not use them |
| Merikoski's second theorem, primes x² + (y³ + z³)², where Merikoski proved 10% | **open** here: a sieve found by linear programming gives about 99.55% (**numerical**, not a proof) |
| a constant for the unweighted count | **open** |
| no constant above 60% for this problem in the literature | as far as I could find (see Sources) |
| Section 13, Theorem 3: in Ford and Maynard's model, Li's information for x³ + 2y³ with a patched Legendre sieve has value at least 0.7637 (a simpler version: 0.7282), for every g below 5/67 at once | **proved** in the paper (Lemmas L1 and L2), with the integrals bounded by computer: upper Riemann sums in floating point with every value inflated by a relative 10⁻⁹, and box covers in exact rational arithmetic; a checking agent's own programs give 0.763799 and 0.728289. Lemma L1(vi) (no vector with seven to nine parts) is **checked by computer** (exact branch-and-bound, two programs) |
| Section 13: hence at least 0.7637 times the expected count in Ford and Maynard's model, through their Theorem 7.3(a) | **argued**: two steps are not written out, the same two as for the first form (membership in their class 𝒢₁, and integers with a repeated prime factor, not tested for this sieve) |
| Section 13: whether 0.7637 is best possible for Li's information | **open**: a floating-point linear program suggests about 0.80 (**numerical**, not checked) |
| Section 13, Claim L: the same sieve on Li's own estimates gives at least (0.7637 − ε) times the expected count | **argued**, as an outline only; **not proved**. One AI checking agent went through it step by step against Li's and Heath-Brown's papers, found no break, and asked for eight repairs, all now in the outline. It rests on Li's technical estimates (Li's Lemma 2 and Propositions 2 and 3) as Li states them; nobody here has re-checked those |

## What is in this repository

- [paper/](paper/): the paper (`paper.pdf`, its source `paper.tex`, and `refs.bib`), with complete proofs of
  Theorems 1 and 2 and of Section 13's Theorem 3 (Section 13's Claim L is an outline).
- [scripts/](scripts/): the computer checks, in Python 3 with the standard library only (nothing to install).
- [CHECKS.md](CHECKS.md): how to reproduce every number, with the outputs I got; [outputs/](outputs/) has every
  output file as printed.
- [HISTORY.md](HISTORY.md): how this came about, in order, including what did not work at first.
- [notes/](notes/): related results in the same framework (see "Related results" below).
- [LEAN_PLAN_LI.md](LEAN_PLAN_LI.md): a plan for checking Section 13's Theorem 3 in Lean, and Claim L on the
  assumption of Li's and Heath-Brown's estimates. It is a plan only; nothing of it is built.

## How to check it

Each of these commands takes about a minute or less on a laptop and needs only Python 3.9 or later. Run them from the
repository's top folder.

| what it checks | command |
|---|---|
| the value 1 − 24 I₅, with rigorous error bounds | `python3 scripts/v5_rig_sk.py 1/4 1/3 1e-11 6` |
| the explicit constants (Theorem M of the paper), in exact fractions | `python3 scripts/constants.py` |
| the same constants and the value, by a second program | `python3 scripts/consts_I5_omega.py` |
| exact cancellation (Lemma G) on every lattice point, for example N = 1009 | `python3 scripts/lattice_GP.py G 1009` |
| the margin patch (Lemma P) on every lattice point, sums slightly above 1 | `python3 scripts/check_P_above1.py 1/360 720 722 5` |
| a control: remove one weight, and the test must fail (749 failures) | `python3 scripts/check_P_above1.py 1/360 720 721 5 no5` |
| Lemma P at a realistic margin (η = 10⁻⁴), random exact points | `python3 scripts/random_P.py 1 1500000` |
| the impostor never goes below −1 | `python3 scripts/fixed_eps_fake.py 0` |
| integers with a repeated prime factor (the argued step of the exact-limit identity) | `python3 scripts/repeated_parts_gss.py 601` |
| Section 13: the bound on the two-piece set J_H, uniform over Li's range | `python3 scripts/li_J_exact_u.py 149/2000 5/67 100000` |
| Section 13: Theorem 3 from the bounded integrals, in exact fractions | `python3 scripts/li_pl_combine3.py` |
| Section 13: no vector with seven parts (also 8 and 9), exact branch-and-bound | `python3 scripts/bb.py 7 0 5/67` |
| Section 13: Li's two losses c₃ and c₅ recomputed from Li's integrals (for the note on the last step of the arXiv version) | `python3 scripts/li-checks/li_consts.py 5/67 3000000 2` |

The proofs do not depend on the lattice tests. The only places where a computer is needed are the decimal value of
1 − 24 I₅ and the explicit constants; both are computed with exact fractions and rigorous error bounds. Section 13
also needs the computer, for the bounds on its integrals and for Lemma L1(vi); the slower of those runs (two to
three minutes each) are in [CHECKS.md](CHECKS.md), section 9. [CHECKS.md](CHECKS.md) lists every run with its
output.

## How this work was done

I did this work with the help of AI agents (Anthropic's Claude). The agents ran the literature searches, wrote the
proofs and the programs with me, and checked each other independently. For each step, a
separate checking agent tried to break the argument: it re-derived the proof line by line against Merikoski's and
Ford and Maynard's papers and recomputed the numbers with programs of its own ([HISTORY.md](HISTORY.md), section 9,
lists the few that no second program has recomputed). At the end, another agent read the
whole paper as a strict referee would. These checks found real problems as well as slips. The first check found
that the step from Merikoski's estimates to the sieve was only sketched, so I wrote it out in full. One sieve needed
a repair on a set of measure zero. The writing had two small slips and one sign the wrong way round, and there was
a list of presentation fixes. All are corrected, and none changed a theorem or a number
([HISTORY.md](HISTORY.md)). A later check found a small gap in the proof of Theorem 2 at the lower edge of the
Type II window; the paper now closes it by building the impostor from primes a hair below X^(1/4), which changes no
number. I directed the work and am responsible for the result.

There is no formal (Lean) proof here; the computer checks are the Python programs in `scripts/`.
[LEAN_PLAN_LI.md](LEAN_PLAN_LI.md) says how Section 13's Theorem 3 could be checked in Lean; nothing of it is built.
**No person has read any of this yet**: not the proofs and not the programs, and no person has read Section 13 at
all; its outline of Claim L has been checked only by an AI checking agent. I would welcome a line-by-line reading,
above all of Sections 4–5 of the paper (Theorem B, the step from Merikoski's estimates to the sieve), Section 10
(the impostor, and how it applies to Merikoski's exact setting) and Section 13. Please open an issue for any error,
gap or unclear step, however small.

## Related results

- **The Ford–Maynard conjecture.** Ford and Maynard conjectured that the worst impostors are the simple ones that
  leave the Type II numbers alone. [notes/ford-maynard-conjecture.md](notes/ford-maynard-conjecture.md) states the
  regions of their parameters where I could prove this, with the status of each statement (for real sequences, one
  step is still open on the four-prime region, and some statements have not yet had that check).
- **Section 13: Xiannan Li's primes x³ + 2y³ with y small.** Li proved in 2021 that primes x³ + 2y³ with y
  about x^(1−g) occur in the expected order of magnitude, for every g below 5/67. Section 13 of the paper runs this
  paper's method on Li's estimates. What it proves: in Ford and Maynard's model, a Legendre sieve with one patch
  (it subtracts 3/2 for certain products of three small primes) has value at least 0.7637 on all of Li's range
  (Theorem 3). What it only outlines: Claim L, the step from the model to Li's own estimates. The status of each
  part is in the table above. While writing it, I noticed that in the last step of the arXiv version of Li's paper
  (arXiv:2111.05403v1), as I read it, the losses are measured in a unit three times the expected count, so the
  printed constant 0.392 does not follow from the printed numbers. The journal version may differ; I have not read
  it. The paper says this in one sentence and a footnote (Section 13.1), and [HISTORY.md](HISTORY.md), section 10,
  says how it came up. None of it takes away from Li's method, on which Claim L rests.
- **Maynard's incomplete norm forms.** [notes/maynard-incomplete-norm-forms.md](notes/maynard-incomplete-norm-forms.md)
  is a plan, not a proof, for the same kind of step on James Maynard's theorem on incomplete norm forms: Maynard's own
  estimates would give, for example, at least 92.1% of the expected count for n = 7, k = 2, in place of the 1% Maynard's
  sieve gives. An AI checking agent upheld the plan with fixes; nobody has written it out as a proof.

## My other work

- **The method behind this**, for the curious and for anyone else who wants to do similar things: how I look for
  the limits of proof methods (the detective, clue and impostor picture, barrier sheets, and a "periodic table of
  obstructions"), with its history, including a test of the method that came out negative:
  [jacobalansussman/periodic-table-of-obstructions](https://github.com/jacobalansussman/periodic-table-of-obstructions).
  This paper is its clearest worked example.
- **The quasi-Riemann tracker**: my contributions to the community's tracker
  [GTimG/QuasiRiemannTracker](https://github.com/GTimG/QuasiRiemannTracker), Lean proofs of lines to the right of
  which no Dirichlet L-function vanishes, among them θ = 0.8739558 (#86), which the tracker merged on 28 October
  2026; and a map of dead ends for anyone aiming at a big step. Others have since gone below my bounds: on 3 November
  2026 the tracker's record is Joseph Bebel's θ = 0.8733819666 (#103). My proofs and the map are in
  [jacobalansussman/qrh-zero-free-bounds](https://github.com/jacobalansussman/qrh-zero-free-bounds).
- **Fast Fourier transforms**: a proof, checked in Lean 4, of OpenAI's statement that one program computes the
  discrete Fourier transform of every length in O(n (log n)^z) operations with z < 1, in their cost model (a
  random-access machine with exact arithmetic):
  [jacobalansussman/wht-power-saving-lean](https://github.com/jacobalansussman/wht-power-saving-lean).

## Credits

- **Jori Merikoski** proved all the arithmetic input: the sequences, the Type I and Type II estimates
  (Merikoski's Propositions 12 and 25), the Siegel–Walfisz property of the coefficients of the form (4.2), and the
  Harman-sieve scheme my proof follows.
- **Kevin Ford and James Maynard** built the framework that makes the exact answer visible: the scores of a sieve,
  the best possible constants for given estimates, the truncated Linnik function, the fragmentation relation and
  the method for building impostors.
- **Glyn Harman** created the sieve method (Harman's sieve).
- **John Friedlander and Henryk Iwaniec** proved that x² + y⁴ represents infinitely many primes, the theorem
  that Merikoski extends;
  Merikoski's sketch of the evenly-spread step uses their Siegel–Walfisz bound.
- **D. R. Heath-Brown and Chaohua Jia**: their bound for Buchstab's function enters the explicit constants.
- **H. L. Montgomery and R. C. Vaughan**: the Brun–Titchmarsh inequality in their form is used in the bridge.
- **A. Grundmann and H. M. Möller**: their cubature rules (1978) are used in the rigorous enclosure of I₅.
- **Xiannan Li** proved all the arithmetic input of Section 13: the Type I and Type II estimates for x³ + 2y³ with
  y small and the prime ideal sums for Li's comparison sequence.
- **Roger Heath-Brown** created the method for x³ + 2y³ that Li's paper follows (2001); Section 13 also uses Heath-Brown's
  Lemma 7.1 and boxing of prime sizes.
- **H. Davenport**: Davenport's principle of Lipschitz (1951) counts the lattice points in one step of Claim L.
- **James Maynard**: Maynard's theorem on incomplete norm forms and its estimates are the subject of the note in
  `notes/`.

### Whose ideas these are

These are the names I use in this repository for the ideas I borrowed, with what each one does and whose it is.
The papers are listed under Sources.

| Name used here | What it does | Whose |
|---|---|---|
| Merikoski's estimates | the Type I and Type II estimates for x² + (y² + 1)² (Merikoski's Propositions 12 and 25) and the Siegel–Walfisz property of the coefficients of the form (4.2): the arithmetic input of the main result | Jori Merikoski |
| Harman's sieve | the sieve method; my proof follows Merikoski's Harman-sieve scheme | Glyn Harman |
| the Ford–Maynard framework | the scores of a sieve, the best possible constants for given estimates, the truncated Linnik function, the fragmentation relation and the method for building impostors | Kevin Ford and James Maynard |
| the Ford–Maynard conjecture | the worst impostors are sequences that satisfy the Type II estimate trivially: they leave every number with a divisor in the Type II range alone | Kevin Ford and James Maynard |
| the Friedlander–Iwaniec theorem | x² + y⁴ represents infinitely many primes; Merikoski's theorem extends it, and Merikoski's evenly-spread step uses their Siegel–Walfisz bound | John Friedlander and Henryk Iwaniec |
| the Heath-Brown–Jia bound | a bound for Buchstab's function, used in the explicit constants | D. R. Heath-Brown and Chaohua Jia |
| the Brun–Titchmarsh inequality, in the Montgomery–Vaughan form | an upper bound for the number of primes in an interval, used in the bridge | H. L. Montgomery and R. C. Vaughan |
| the Grundmann–Möller cubature rules | integration rules on a simplex, used in the rigorous enclosure of I₅ | A. Grundmann and H. M. Möller |
| Li's estimates | the Type I and Type II estimates for x³ + 2y³ with y small, and the prime ideal sums for Li's comparison sequence: all the arithmetic input of Section 13 | Xiannan Li |
| Heath-Brown's method for x³ + 2y³ | the method Li's paper follows; Section 13 also uses Heath-Brown's Lemma 7.1 and boxing of prime sizes | Roger Heath-Brown |
| the principle of Lipschitz, in Davenport's form | counts the lattice points in a region; used in one step of Claim L | H. Davenport |
| Maynard's theorem on incomplete norm forms | primes represented by incomplete norm forms; its estimates are the subject of the note in `notes/` | James Maynard |

## Licence

The paper (`paper/`) remains licensed under CC BY 4.0 ([paper/LICENSE](paper/LICENSE)). The original scripts and other material outside `paper/` in the current revision are licensed under [MITNC-1.0](LICENSE), except material covered by separate notices. The [prior Apache-2.0 grant](https://github.com/jacobalansussman/sieve-ceilings/blob/976a39689c609a753267058696304520d9032a36/LICENSE) still applies to previously released copies. See [NOTICE](NOTICE).

## Citing

See [CITATION.cff](CITATION.cff).

## Sources

- J. Merikoski, *The polynomials X² + (Y² + 1)² and X² + (Y³ + Z³)² also capture their primes*, Proc. London Math.
  Soc. (3) 127 (2023), no. 4, 1057–1133, doi:10.1112/plms.12557; arXiv:2112.03617v3 (the version whose numbering
  the paper follows).
- K. Ford and J. Maynard, *On the theory of prime-producing sieves*, arXiv:2407.14368v1 (2024).
- G. Harman, *Prime-Detecting Sieves*, London Mathematical Society Monographs (New Series) 33, Princeton University
  Press, 2007.
- J. Friedlander and H. Iwaniec, *The polynomial X² + Y⁴ captures its primes*, Ann. of Math. (2) 148 (1998),
  945–1040.
- D. R. Heath-Brown and C. Jia, *The largest prime factor of the integers in an interval. II*, J. Reine Angew.
  Math. 498 (1998), 35–59.
- H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134.
- A. Grundmann and H. M. Möller, *Invariant integration formulas for the n-simplex by combinatorial methods*, SIAM
  J. Numer. Anal. 15 (1978), no. 2, 282–290, doi:10.1137/0715019.
- X. Li, *Prime values of a sparse polynomial sequence*, arXiv:2111.05403v1 (2021), the only arXiv version and the
  one Section 13 follows; journal version Duke Math. J. 171 (2022), no. 1, 101–208, doi:10.1215/00127094-2021-0014
  (not read for this paper).
- D. R. Heath-Brown, *Primes represented by x³ + 2y³*, Acta Math. 186 (2001), no. 1, 1–84,
  doi:10.1007/BF02392715.
- H. Davenport, *On a principle of Lipschitz*, J. London Math. Soc. 26 (1951), 179–183.
- J. Maynard, *Primes represented by incomplete norm forms*, arXiv:1507.05080v2 (2019), for the note in `notes/`.
- Literature searches of 28 October 2026 (citations of Merikoski's paper, Merikoski's later papers, the versions of Ford
  and Maynard's paper, Ford's talk slides) found no constant above 0.6 for this problem.
- The work was done from 26 to 29 October 2026 (Section 13 and the note on Maynard's theorem on 28 and 29
  October); HISTORY.md gives the order of events.
- Section 13's checks: the independent check of the step to Li's estimates upheld it with eight fixes (29 October
  2026); the outputs of the programs are in `outputs/`, and CHECKS.md, section 9, lists the runs.
