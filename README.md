# Paper 13 — Chen's theorem with almost equal summands / small primes, band-weight LP

Status 2026-12-28: draft revised after three internal reviews (of commits cd24a13, d279b6a, f755b6d), not refereed.
Repository (private): https://github.com/Ruqing1963/chen-almost-equal-summands-band-weights

## What is obtained
- **Problem A** (`|p − N/2| ≤ N^θ`, record 0.97, Cai 2008): **θ = 0.969** (Theorem 1.2, Corollary 1.3).
  Explicit 8-band weight W*, enclosure Λ_short(0.969; W*) ∈ [0.018911, 0.024410] (ends rounded outwards).
  The LP optimum is negative at 0.968, so 0.965–0.960 are NOT reached (C(0.960) ≈ −0.39).
- **Problem B** (`p ≤ N^θ`): the current value is **0.9409** (R. Li, arXiv:2309.03218v7), not 0.941.
  **No unconditional improvement.** Wu's mean value theorem covers only products n = a p' with
  a ≤ N^β, β < (5θ−3)/2; with it alone the LP is positive only for θ ≥ 0.955.
  Conditional Proposition 1.5: under Hypothesis M (two parts: mean value theorem for all patterns, as Cai's
  Lemma 8 gives for his sets, and an upper bound for the pattern counts) the same W* gives θ = 0.939,
  Λ_small(0.939; W*) ∈ [0.020644, 0.026153]. LP negative at 0.935. At θ = 0.939 the hypothesis needs
  k ≤ N^0.928, Wu stops at N^0.8475.

## Revision of 2026-12-26 (answers to the review)
1. **Patterns.** A pattern must be *realisable*: (sum of lower band ends) < 1 ≤ (sum of upper band ends).
   Boundary patterns (upper sum = 1, mass 0) are kept in the admissibility condition and in the proof.
   For W* at θ = 0.969 the only realisable pattern that cannot be switched is 13 × band 0 (W* = −9/4);
   there are 6 boundary patterns, all switchable. The enclosure script now enumerates and checks them.
2. **End points.** Theorem 1.1 and Definition 1 are stated for 3/5 < θ < 1 only. The intervals have integer
   ends (y0 = N/2 − ⌊U⌋ − 1, h0 = ⌊U⌋; y0 = N − ⌊N^θ⌋ − 1, h0 = ⌊N^θ⌋); the inequalities x/2 ≤ y0,
   y0 + h0 ≤ x, h0 ≤ x^θ are proved in the text. The estimate (3.2) keeps its three terms; no condition
   θ − α0 > 1/2.
3. **Hypothesis M** is restated in two parts with the uniformity that is used. The main term under the
   hypothesis is written out: repeated prime (square multiples), band ends (Σ (h0/p' + 1)), pattern count.
4. **Rounding.** All printed interval ends are rounded outwards. The script applies an explicit a-priori
   factor G(n) = 1 + (n + 64)·2^-52 to every sum of n non-negative terms and prints the largest factor per
   site (Table 5 of the draft); cell widths are exact quotients. This is still NOT interval arithmetic.
   Mesh 24 (`python verify_short_small_enclosure.py 24`): [0.019535, 0.024001] and [0.021271, 0.025743].
   The finer mesh, the LP script, and the use of the same weight W* in Paper 14 are stability checks of one
   computation, not independent verifications.

## Files
- `paper13_chen_short_small_draft.tex/.pdf` — draft.
- `chen_short_small_lp.py` — single thread, ~50 s; writes `chen_short_small_lp.json/.log` (unchanged in the
  revision; it only sees patterns of positive mass on its grid).
- `verify_short_small_enclosure.py` — independent code, single thread, ~10 s (argument = mesh multiplier,
  default 16); writes `verify_short_small_enclosure_<mult>.json/.log` (16 and 24 are in the repository).
- `make_paper13_figures.py` — `fig1_exponent_history.pdf`, `fig2_constant_curves.pdf`, `fig3_band_weights.pdf`.

## Open points before sending out
1. Theorem 1.2 depends on the weighted inequality with pair marks of Paper 12 (unrefereed; it gives 0.9358 for
   Chen's constant at level 1/2, above Wu's published 0.899). If that framework has an error, 0.969 falls too.
2. Wu's Theorem 2 (Quart. J. Math. 44, 1993) is used as quoted in Li's Lemma 4.3; the original was not read.
3. Margin 0.019 against terms of size 15; the enclosure has a-priori rounding bounds (now itemised), not
   directed rounding, and no second, independently written program has confirmed it.
4. Literature search for exponents below 0.97 was brief (Li's arXiv papers only; his Part III PDF was not readable).
5. The weights of Wu 2004 / Cai 2008 / Cai 2015 are not reproduced; calibration is the three-term weight
   (zero at θ = 0.9760 in problem A) and Paper 12's level-1/2 numbers.
6. Hypothesis M: not examined whether Cai's proof (Taiwanese J. Math. 19, Lemma 8) extends to all patterns;
   part (ii) (pattern counts in an interval of length N^θ) is also unproved for small largest band.

## Revision of 2026-12-28 (after the third internal review, of commit f755b6d; package `Astra 6.3审稿意见/十四篇论文复审包`, folder `paper13/round3`; verdict: branch A to a specialist, branch B stays conditional)

Text only; no program and no number is changed. The review closed the end-point question for 0.969 (its own
enumeration of 16,641 window cases agreed) and reran the enclosure with 16 cells:
A [0.018911, 0.024410], B [0.020644, 0.026153]; 5347 patterns, 3235 positive, 6 boundary patterns.

- **Two results, two statuses.** Abstract, date line, Section 1.3, Proposition 5.x(c), the stability paragraph and the
  captions of Figures 1 and 2 now say, next to every occurrence of 0.939, that it holds under Hypothesis M only;
  0.969 (almost equal summands) is the only unconditional result.
- **The gap of Hypothesis M is written out:** Wu's range ends at N^{(5θ−3)/2} = N^{0.8475}, the hypothesis needs
  N^{0.928} (gap 0.0805), and in addition the short-interval pattern count (part (ii)).
- **Exact comparison at the band edge:** c_sw = 31/400 = 155/2000 against e_1 = 156/2000 (margin 1/2000) is
  stated as a comparison of fractions; `verify_short_small_enclosure.py` already compares `Fraction`s (line 267).
  The limiting argument for boundary (zero-mass) patterns in Section 3 is kept.
- **Lemma 2.2 (Wu):** quoted via R. Li, arXiv:2309.03218v7, Lemma 4.3. **Wu's original paper (1993) was not
  consulted**; the attribution "Theorem 2" and the ranges are Li's. This remains open.

### Literature check of 2026-12-28 (updates open point 2 and the "Lemma 2.2 (Wu)" line above)

Lemma 2.2 was compared with R. Li, arXiv:2309.03218v7, Lemma 4.3: it agrees clause by clause (hypothesis on g,
3/5 < t ≤ 1, 0 ≤ β < (5t−3)/2, level x^{t−1/2}(log x)^{−B}, the three maxima, (k,d)=1, main term; B = 3A + C + 34 there).
A second quotation of the same theorem, Wu, arXiv:0705.1652v1 (Acta Arith. 114, 2004), Lemma 2.4, has the same level
and the same range M = x^{(5θ−3)/2−ε} (for f ≪ 1). Both are noted after the lemma. Wu's 1993 paper itself is not
online and was still not read.
