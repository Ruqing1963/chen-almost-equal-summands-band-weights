# Paper 13 — Chen's theorem with almost equal summands / small primes, band-weight LP

Status 2026-12-24: draft, 11 pages, not refereed.
Repository (private): https://github.com/Ruqing1963/chen-almost-equal-summands-band-weights

## What is obtained
- **Problem A** (`|p − N/2| ≤ N^θ`, record 0.97, Cai 2008): **θ = 0.969** (Theorem 1.2, Corollary 1.3).
  Explicit 8-band weight W*, enclosure Λ_short(0.969; W*) ∈ [0.018911, 0.024409].
  The LP optimum is negative at 0.968, so 0.965–0.960 are NOT reached (C(0.960) ≈ −0.39).
- **Problem B** (`p ≤ N^θ`): the current value is **0.9409** (R. Li, arXiv:2309.03218v7), not 0.941.
  **No unconditional improvement.** Wu's mean value theorem covers only products n = a p' with
  a ≤ N^β, β < (5θ−3)/2; with it alone the LP is positive only for θ ≥ 0.955.
  Conditional Proposition 1.5: under Hypothesis M (mean value theorem for all patterns, as Cai's Lemma 8 gives
  for his sets) the same W* gives θ = 0.939, Λ_small(0.939; W*) ∈ [0.020645, 0.026153]. LP negative at 0.935.

## Files
- `paper13_chen_short_small_draft.tex/.pdf` — draft.
- `chen_short_small_lp.py` — single thread, ~50 s; writes `chen_short_small_lp.json/.log`.
- `verify_short_small_enclosure.py` — independent code, single thread, ~12 s (argument = mesh multiplier,
  default 16); writes `verify_short_small_enclosure_16.json/.log`.
- `make_paper13_figures.py` — `fig1_exponent_history.pdf`, `fig2_constant_curves.pdf`, `fig3_band_weights.pdf`.

## Open points before sending out
1. Theorem 1.2 depends on the weighted inequality with pair marks of Paper 12 (unrefereed; it gives 0.9358 for
   Chen's constant at level 1/2, above Wu's published 0.899). If that framework has an error, 0.969 falls too.
2. Wu's Theorem 2 (Quart. J. Math. 44, 1993) is used as quoted in Li's Lemma 4.3; the original was not read.
3. Margin 0.019 against terms of size 15; the enclosure has a-priori rounding bounds, not interval arithmetic.
4. Literature search for exponents below 0.97 was brief (Li's arXiv papers only; his Part III PDF was not readable).
5. The weights of Wu 2004 / Cai 2008 / Cai 2015 are not reproduced; calibration is the three-term weight
   (zero at θ = 0.9760 in problem A) and Paper 12's level-1/2 numbers.
6. Hypothesis M: not examined whether Cai's proof (Taiwanese J. Math. 19, Lemma 8) extends to all patterns.
