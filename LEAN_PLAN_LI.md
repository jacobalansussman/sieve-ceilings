# A Lean plan for the x³ + 2y³ section

Jacob Sussman

Section 13 of the [paper](paper/paper.pdf) treats Xiannan Li's primes x³ + 2y³ with y about x^(1−g). It has two
kinds of result. Theorem 3 (with Lemmas L1 and L2) is proved: it gives the value 0.7637 for a patched Legendre
sieve in Ford and Maynard's model. Claim L carries that value over to Li's own estimates, but only as an outline,
so it is not proved. This note says how both could be checked in Lean, what already exists, and how big the job
looks. **Nothing here has been built.** This is a plan, and every size and time in it is a guess.

## In plain words

Lean is a strict referee: it accepts a proof only when every step is written out and checked by the computer.
The work splits into three layers.

1. **The model (Theorem 3, Lemmas L1 and L2).** This is geometry of finitely many inequalities and a few
   integrals. Nothing in it depends on anyone's estimates, so it can be checked in full. It is the natural first
   step and the smallest one.
2. **Claim L, with Li's and Heath-Brown's estimates as stated hypotheses.** Lean would check that *if* their
   lemmas hold exactly as they state them, then at least 0.7637 times the expected number of these primes exist.
   This turns my outline into a checked proof, conditional on their papers. It is a large but ordinary
   formalization job. Its main risk is in stating the hypotheses: a hypothesis written down more strongly than
   the source proves would make the conditional theorem worthless, so each one must be compared with the source by
   a person.
3. **Proving their estimates in Lean.** Li's paper and Heath-Brown's paper together run to almost two hundred
   pages of analytic number theory, and Lean's library does not yet have the prime ideal theorem with an error
   term, let alone the rest. This layer is out of reach for now, and I do not try to size it.

The plan below is for layers 1 and 2.

## 1. The end products, exactly

Layer 1 would prove the statements of Section 13.3 of the paper as they stand. In outline (a sketch, not
compiled Lean):

```lean
-- τ ∈ [149/2000, 5/67]; θ = (1+τ)/3, T = (1−τ)/2, ν = (1−5τ)/6
def HOver (τ : ℚ) (k : ℕ) : Set (Fin k → ℝ)          -- sorted, sum 1, parts ≥ ν, no proper subsum in [θ, T]
def gTau (τ : ℚ) {m : ℕ} (y : Fin m → ℝ) : ℝ         -- the four cases of the patched sieve
def F (τ : ℚ) {k : ℕ} (x : Fin k → ℝ) : ℝ := ∑ I ∈ Finset.univ.powerset, gTau τ (x ∘ I.orderEmbOfFin rfl)

theorem lemmaL1 (hτ : 0 < τ ∧ τ ≤ 5/67) (hx : x ∈ HOver τ k) : F τ x ≤ 0    -- with parts (i)–(vi)
theorem lemmaL2 ...                                                          -- the two-piece criterion
theorem theorem3 (hτ : 149/2000 ≤ τ ∧ τ ≤ 5/67) :
    0.7637 ≤ 1 + ∫ x in HOver τ \ J τ, F τ x ∂μ   ∧   0.7282 ≤ 1 + ∫ x in HOver τ, F τ x ∂μ
```

Here μ is dx/(x₁⋯x_k) on sorted vectors, summed over the number of parts k.

Layer 2 would prove Claim L exactly as it stands in Section 13.4, with the repairs the outline already includes:

```lean
theorem claimL (H : LiHeathBrown.Hypotheses) (hg : 0 < g ∧ g < 5/67) (hε : 0 < ε) :
    ∃ X₀, ∀ X ≥ X₀,
      (0.7637 - ε) * (σ₀ * η X ^ 2 * X * Y g X / (3 * Real.log X))
        ≤ #{(x, y) : ℤ × ℤ | X < x ≤ X(1+η X), Y g X < y ≤ Y g X (1+η X), (x³ + 2y³).Prime}
```

Here η X = (log X)^(−B₀), with B₀ the constant of Li's Theorem 1, and Y g X = X^(1−g). The count on the right is
a finite set of integer pairs. The structure `Hypotheses` bundles the estimates listed in Section 3 below. The
constant σ₀ is a product over primes that converges only conditionally. Its convergence follows from the prime
ideal theorem for ℚ(∛2) with an error term, which is one of the hypotheses, together with Mertens-type estimates
over ℚ.

## 2. What already exists

In Mathlib (the version of 24 September 2026; see Sources):

- **Number fields.** Rings of integers, ideal norms, unique factorization of ideals, the Minkowski bound and the
  criteria for class number 1 (Anne Baanen, Riccardo Brasca, Xavier Roblot), Eisenstein criteria for computing a
  ring of integers, the asymptotic count of ideals of norm up to x and the residue of the Dedekind zeta function
  (Xavier Roblot), Dirichlet density of sets of prime ideals.
- **Sieves.** The Selberg upper-bound sieve over the integers (Arend Mellendijk): upper-bound sieves, the Λ²
  weights and the diagonalised main term. There is no lower-bound sieve or Fundamental Lemma.
- **Primes.** Chebyshev's bounds (Alastair Irving, Terence Tao, Ruben Van de Velde) and Dirichlet's theorem on
  primes in progressions.
- **Measure theory.** Lebesgue measure on boxes, set integrals and their monotonicity: all that the box covers of
  layer 1 need.

Outside Mathlib, two projects prove the prime number theorem: PrimeNumberTheoremAnd (Alex Kontorovich, Terence Tao
and many contributors) and StrongPNT. OpenAI's public Lean project lists both as dependencies, pinned together with
the same Mathlib version as above. I have not built them, and I have not checked whether either one proves the
prime ideal theorem for a number field.

I found nothing in Lean for the field ℚ(∛2), the prime ideal theorem with an error term, the Fundamental Lemma of
sieve theory, Buchstab's identity over ideals, or any estimate of Heath-Brown or Li. My search was of Mathlib and
of the projects above only, so something may exist elsewhere.

## 3. Layer 1: the model

Every inequality in Lemmas L1 and L2 is linear in the parts x₁, …, x_k and in τ jointly, because θ, T and ν are
linear in τ. So each step is a job for Lean's `linarith`, and an exhaustive case split can be checked by the
kernel without any analysis.

| Piece | How | Size (lines, guess) |
|---|---|---|
| Definitions: sorted vectors, subsums, H_over, the patched sieve g_τ, F, the measure μ | Finite sums over subsets; μ as Lebesgue measure on k−1 coordinates with density 1/(x₁⋯x_k) | 400–800 |
| Lemma L1 (i)–(v), two to six parts | The paper's proof: the pairing argument for even k, the case analysis for k = 3 and 5 | 2,000–4,000 |
| Lemma L1 with slack | The same proof with every strict inequality kept with a margin (at least 0.016), for vectors whose sum is slightly above 1 and whose parts may be slightly below ν. Step 4 of Claim L needs this form, so it is best written this way from the start | +500–1,000 |
| Lemma L1 (vi), seven to nine parts | A box checker written in Lean and proved sound once, then run by the kernel on the exclusion certificates. The programs behind the paper used 1,143, 549 and 339 boxes; the data is generated, not written by hand | 800–1,500, plus data |
| Lemma L2 | Direct, as in the paper | 300–600 |
| Theorem 3: from Lemma L1 to the bound 1 − 2(I₃ + J) − (3/2)Q′ − 2μ₅ − 15μ₆ | The region decomposition in the paper's proof; the vectors with a subsum equal to 1/2 have measure zero | 1,500–3,000 |
| Theorem 3: the six numbers | Rational box covers: the mass of each box is at most its volume times the largest value of 1/(x₁⋯x_k) on it, which sits at a corner. All arithmetic is in fractions, so no logarithms are needed. Each region is taken over all τ in the range at once, with τ as one more box coordinate | 1,000–2,000, plus data |

Two notes on the numbers. The enclosures in the paper use inner integrals in closed form (with logarithms) and
covers of up to about 400,000 boxes. A Lean version should start with coarser covers and a slightly weaker target,
say 0.75 and 0.72, and tighten afterwards. A coarser cover costs little: for μ₅, a cover of about 36,000 boxes
gives 1.06·10⁻³ in place of 7.56·10⁻⁴, which lowers the final constant by about 0.0006. Running the checker by
kernel reduction keeps the trusted part small. A faster native evaluation would add the compiler to what has to
be trusted, and I would avoid it.

Layer 1 in total: about 7,000–14,000 lines written by hand, plus generated certificate data.

Ford and Maynard's Theorem 7.3(a), which the paper uses to state the value in their model, is not part of this
plan. Claim L does not use it, and Theorem 3 is a statement about integrals only.

## 4. Layer 2: Claim L from stated hypotheses

**The setting.** K = ℚ(∛2), its ring of integers ℤ[∛2], and the norm N(x + y∛2) = x³ + 2y³. That ℤ[∛2] is the
whole ring of integers follows from two Eisenstein arguments: x³ − 2 at the prime 2, and (x − 1)³ − 2 at the prime
3. These are the only primes that divide the discriminant −108. Class number 1 follows from the Minkowski bound,
which is about 2.94: only prime ideals of norm 2 need checking, and the only one is (∛2), since (2) = (∛2)³. Li's Lemma 1 (the prime factors of an element of
𝒜 have degree one and distinct norms) is elementary and should be proved, not assumed. Together: 1,500–3,000 lines.

**The hypotheses.** These are the estimates that the Status paragraph of Claim L takes as stated. Each would be a
field of the structure `Hypotheses`, copied as closely as possible from the source, with its equation numbers in
a comment.

| From | What | Kind | In Lean |
|---|---|---|---|
| Li, Lemmas 2–5 | Type I estimates for 𝒜, ℬ and two related sets | stated lemmas | hypotheses. Lemma 2 counts lattice points in a box, with Fourier analysis, and may be provable directly; I have not looked into how long that would take |
| Li, Lemma 8 | prime ideal theorem for K with error x·exp(−c√log x) | stated lemma | hypothesis; it also gives σ₀ and π(ℬ) |
| Li, Lemma 9 | prime ideal sums over sets whose sections are unions of boundedly many intervals | stated lemma | hypothesis, or derived from Lemma 8 |
| Li, Lemmas 11 and 13 | square-free reduction for ℬ; replacing d_S by h_S | stated lemmas | hypotheses |
| Li, (36) and Propositions 2–3 | the Type II estimate for boxed products of prime ideals | stated, after a reduction Li takes from Heath-Brown | one hypothesis in the form (36), uniform in the coefficients c_R and the boxes, with errors that save any power of log X |
| Li, step for e_S | "a small modification of Lemma 3.9 in [HB]" | argued in the source, not stated | must be written out as a precise statement first; a person should check that the source supports it |
| Heath-Brown, proof of Lemma 3.5 | the Fundamental Lemma step | an argument, not a stated result | best proved in Lean from Li's Type I lemmas and a Lean Fundamental Lemma, which would be new for the library: 3,000–8,000 lines |
| Heath-Brown, Lemma 7.1 and (6.4)–(6.5) | an upper-bound sieve for 𝒜; prime-power terms | stated | hypotheses |

Writing these down is the delicate part of the whole project. The quantifiers matter: which constants may depend
on which parameters, and uniformity in the coefficient sequences and in the boxes. Several inputs are arguments
rather than stated results. I would have each hypothesis compared with the source by a person before any proof is
built on it. Statements alone: 1,000–3,000 lines.

**The proof.** One module per step of the outline in Section 13.4:

| Step | Main content | Size (lines, guess) |
|---|---|---|
| 1. Type I | Buchstab's identity over ideals with the weights g_τ; the crossing terms enter the window and become Type II sums | 3,000–6,000 |
| 2. Type II | Choosing the first divisor in the window; boxing the norms; splitting integer coefficients into 0/1 pieces; boundary boxes by Lemma 9 and Heath-Brown's Lemma 7.1; prime ideals in the same box; counting boxes | 6,000–15,000 |
| 3. Invisible numbers on ℬ | Lemma 9 turned into the integral of F; Riemann sums over polyhedra; the shift of the shell | 2,000–5,000 |
| 4. Invisible numbers on 𝒜 | Rescaling with Lemma L1 with slack; thin slabs by Lemma 7.1 | 2,000–4,000 |
| 5. Ideals that are not square-free | The lattice L_P, the bound max(\|x\|, \|y\|) ≥ (p²/3)^(1/3), and a lattice-point count in the box | 1,500–3,000 |
| 6. The second Buchstab step | Lemma L2 geometry; the stopped terms as Type II sums | 2,000–4,000 |
| Assembly | The choice of τ, δ → 0, and the ε–X₀ bookkeeping | 1,000–2,000 |

Layer 2 in total: about 20,000–45,000 lines, beyond the Fundamental Lemma. Step 2 carries the most risk of
growth, since it is the least written out in the paper.

## 5. Order of work and time

1. Layer 1 definitions, Lemma L1 (i)–(v) with slack, Lemma L2. These give a checked result early.
2. The box checker and Lemma L1 (vi).
3. Theorem 3 with coarse covers, then tightened to 0.7637 and 0.7282.
4. The hypothesis file for layer 2, with each entry compared with its source by a person before anything is built
   on it.
5. Steps 5 and 3 (the most self-contained), then 1 and 6, then 4, then 2, then the assembly.

On time: on an earlier project I saw AI agents write about 1,400 lines of checked Lean in two hours. At that pace
layer 1 is about 10–20 hours of writing and layer 2 about 30–65, plus build time and the person's reading of the
hypotheses. Most pieces in each layer are independent, so several can be written at once; with four to six
written side by side, layer 1 might take part of a day and layer 2 one to two days, plus the person's reading of
the hypotheses. Lean projects of this kind
often turn out larger than planned, so these are guesses, not promises.

## 6. What a Lean proof would and would not settle

Layer 1 would make Theorem 3 and Lemmas L1 and L2 fully checked: the value 0.7637 in Ford and Maynard's model,
for the sieve described, on all of Li's range. Layer 2 would make Claim L a checked consequence of Li's and
Heath-Brown's estimates as they state them. The trust would then rest on the hypothesis statements and on the two
papers. Neither layer touches the question of the best constant (the paper's floating-point estimate of about
0.80 is unchecked). Neither depends on the last step of the arXiv version of Li's paper discussed in Section 13.1:
Claim L uses Li's estimates, not the final constant.

## Credits

The mathematics is Xiannan Li's and Roger Heath-Brown's, with Kevin Ford and James Maynard's model of sieve
information. The Lean library pieces named above are the work of their authors and of the Mathlib community. I
did this work with the help of AI agents (Anthropic's Claude). They searched the library and drafted this plan
and its estimates; I directed the work. No person has checked the plan yet.

## Sources

- The paper in this repository, Section 13 (Theorem 3, Lemmas L1 and L2, Claim L and its Status paragraph,
  Section 13.5 for the computer checks and box counts).
- Xiannan Li, arXiv:2111.05403v1, the only arXiv version, read for this plan: the statements of Lemmas 1–5, 8, 9,
  11 and 13, equation (36) and Propositions 2–3. The journal version (Duke Math. J. 171 (2022), 101–208) was not
  read.
- D. R. Heath-Brown, Primes represented by x³ + 2y³, Acta Math. 186 (2001), 1–84.
- Mathlib, commit d13f23b723b8a846827a245b89c10fc7d3f11612 (24 September 2026), Lean 4.34.1. Files read:
  `NumberTheory/SelbergSieve.lean`, `NumberTheory/NumberField/ClassNumber.lean`,
  `NumberTheory/NumberField/Ideal/Asymptotics.lean`, `NumberTheory/NumberField/DedekindZeta.lean`,
  `NumberTheory/NumberField/DirichletDensity.lean`, `NumberTheory/Chebyshev.lean`, and
  `RingTheory/Polynomial/Eisenstein/`. Names searched for and not found: Buchstab, the Fundamental Lemma, the
  prime ideal theorem.
- OpenAI's public repository github.com/openai/math (commit fd4aeeb), `lean/lake-manifest.json`: it pins
  AlexKontorovich/PrimeNumberTheoremAnd at c39a751 and math-inc/strongpnt at 2f5835c, with Mathlib at d13f23b.
- The covers behind the paper's numbers: 408,873 boxes for μ₅ at the finest setting, and 36,287 boxes giving
  μ₅ ≤ 1.055·10⁻³ at a coarser one.
- The pace figure: about 1,400 lines of Lean in two hours, observed on 13 October 2026 on my Walsh–Hadamard
  transform project (jacobalansussman/wht-power-saving-lean).
