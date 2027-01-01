# Paper 13 — Chen's theorem with almost equal summands / small primes, band-weight LP

Status 2027-01-01: preprint (text of 2026-12-30), revised after four internal reviews (of commits cd24a13, d279b6a,
f755b6d, 6dda5be), 19 pp., not refereed.
Repository (private): https://github.com/Ruqing1963/chen-almost-equal-summands-band-weights

Zenodo: DOI [10.5281/zenodo.25868646](https://doi.org/10.5281/zenodo.25868646) (reserved on 2027-01-01; the link
resolves once the record is published). The DOI is printed in the footnote of the first page of the paper.

## What is obtained

Three kinds of statements with different status. The draft keeps them apart.

1. **Proved, given the quoted inputs — Problem A** (`|p − N/2| ≤ N^θ`, record 0.97, Cai 2008): **θ = 0.969**
   (Theorem 1.2, Corollary 1.3). One explicit 8-band weight W*. Its admissibility is a finite check in exact
   rational arithmetic: band edge 156/2000 against c_sw = 155/2000, one forbidden pattern (13 × band 0) with
   W* = −9/4. Its value is enclosed: Λ_short(0.969; W*) ∈ [0.018911, 0.024410] (ends rounded outwards).
   **The proof uses W* only; it does not use the search of item 3.**
2. **Conditional — Problem B** (`p ≤ N^θ`): the current value is **0.9409** (R. Li, arXiv:2309.03218v7), not 0.941.
   **No unconditional improvement.** Wu's mean value theorem covers only products n = a p' with a ≤ N^β,
   β < (5θ−3)/2. Proposition 1.5: under **both parts** of Hypothesis M (mean value theorem for all patterns, as
   Cai's Lemma 8 gives for his sets; and an upper bound for the pattern counts in an interval of length N^θ) the
   same W* gives θ = 0.939, Λ_small(0.939; W*) ∈ [0.020644, 0.026153]. At θ = 0.939 the hypothesis needs
   k ≤ N^0.928, Wu stops at N^0.8475 (gap 0.0805). Neither part can be dropped. With Wu's theorem alone W* is not
   admissible at 0.939 (518 forbidden patterns on its bands, largest W* on them 189/16).
3. **Search — floating point, finitely many grids, neither a proof nor a bound** (Section 4.1, Table 3, Figure 2,
   Numerical statement 1.6). `chen_short_small_lp.py` solves the linear programme of Definition 1 on up to 15
   grids for each θ, with one inequality W_P ≤ 0 for every forbidden pattern (enumerated in exact rational
   arithmetic). Largest values found:

   ```
   Problem A (Wu's theorem)     Problem B (Wu's theorem only)   Problem B (under Hypothesis M)
    θ        largest value       θ        largest value           θ       largest value
    0.972    +0.1352             0.960    +0.2923                 0.941   +0.0725
    0.970    +0.0714             0.955    +0.1551                 0.940   +0.0559
    0.969    +0.0323             0.9525   +0.1042                 0.939   +0.0391
    0.9685   +0.0138             0.950    +0.0643                 0.938   +0.0223
    0.968    -0.0065             0.9475   +0.0242                 0.937   +0.0054
    0.9675   -0.0261             0.945    -0.0164                 0.936   -0.0116
    0.967    -0.0478             0.941    -0.0824                 0.935   -0.0287
    0.965    -0.1342             0.938    -0.1323                 0.932   -0.0806
    0.962    -0.2707             0.935    -0.1829                 0.930   -0.1156
    0.960    -0.3682             0.930    -0.2693
   ```

   A negative entry means that the search found no weight with a positive floating-point value on the grids that
   were tried. It does **not** mean that band weights fail at that θ: there is no monotonicity statement that
   fills the gaps between the grids, and the values change when the bands are refined (problem A at θ = 0.968:
   −0.0130, −0.0077, −0.0065 for band widths 0.02, 0.0125, 0.01; under Hypothesis M at θ = 0.937: −0.0028,
   +0.0050, +0.0054, the sign changes). A positive entry is not a theorem either: only W* is enclosed.
   416 grids in all; the largest W_P on a forbidden pattern returned by the solver is 4.4e-14, and after the
   adjustment W_P ≤ −6e-12 on every forbidden pattern of every grid (exact arithmetic).

## Files
- `paper13_chen_short_small.tex/.pdf` — the paper, 19 pp. (until commit 73900bb the two files were named
  `paper13_chen_short_small_draft.tex/.pdf`).
- `chen_short_small_lp.py` — the search of item 3; single thread, about 17 min; writes
  `chen_short_small_lp.json/.log`. Version of 2026-12-30: rational band edges, forbidden patterns enumerated exactly
  and imposed as inequality rows, the programme solved through its dual, Λ evaluated directly for the weight that is
  returned. Section 4 of its log recomputes the grids of the version of 2026-12-28 with and without the constraints.
  No statement of the paper depends on this script.
- `verify_short_small_enclosure.py` — the enclosure and the admissibility check of W*; independent code, single
  thread, ~10 s (argument = mesh multiplier, default 16); writes `verify_short_small_enclosure_<mult>.json/.log`
  (16 and 24 are in the repository). Unchanged since commit d279b6a.
- `make_paper13_figures.py` — `fig1_exponent_history.pdf` (unchanged), `fig2_constant_curves.pdf`,
  `fig3_band_weights.pdf` (both from the new search output).

## Open points before sending out
1. Theorem 1.2 depends on the weighted inequality with pair marks of Paper 12 (unrefereed; it gives 0.9358 for
   Chen's constant at level 1/2, above Wu's published 0.899). If that framework has an error, 0.969 falls too.
2. Wu's Theorem 2 (Quart. J. Math. 44, 1993) is used as quoted in Li's Lemma 4.3 and in Wu 2004, Lemma 2.4; **the
   original was not read.** The uniformity in the coefficient that the proof needs is now derived (Lemma 2.3) from
   the quoted statement for one bounded function at a time.
3. Margin 0.019 against terms of size 15; the enclosure has a-priori rounding bounds (itemised), not directed
   rounding, and no second, independently written program has confirmed the value. (The search script does
   reproduce the list of forbidden patterns of W* and its floating-point value 0.02199 independently.)
4. Literature search for exponents below 0.97 was brief (Li's arXiv papers only; his Part III PDF was not readable).
5. The weights of Wu 2004 / Cai 2008 / Cai 2015 are not reproduced; calibration is the three-term weight
   (zero at θ = 0.9760 in problem A) and Paper 12's level-1/2 numbers.
6. Hypothesis M: not examined whether Cai's proof (Taiwanese J. Math. 19, Lemma 8) extends to all patterns;
   part (ii) (pattern counts in an interval of length N^θ) is also unproved for small largest band.
7. The search is not exhaustive in any sense: 11 values of α0 (9 under Hypothesis M), band widths 0.02, 0.0125 and
   0.01 only, one rule for the band edges. Whether band weights reach 0.968 in problem A is **not decided** by it.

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

## Revision of 2026-12-30 (after the fourth internal review, of commit 6dda5be; package `Astra审核意见/十三篇论文复审包(1)`, folder `paper13/round4`; verdict: redo the exploratory table)

The review found that the table of optima of the linear programme (old Table 3) did not implement Definition 1, and
that the explicit weight of Theorem 1.2 is not affected. Both findings were checked here and are correct. **No
theorem, no proposition and no number of the enclosure has changed** (0.969; [0.018911, 0.024410]; 0.939 under
Hypothesis M; [0.020644, 0.026153]; 5347 / 3235 / 6 patterns). The numbering of Theorems 1.1, 1.2, Corollary 1.3,
Hypothesis 1.4, Proposition 1.5, Numerical statement 1.6, Lemmas 2.1, 2.2, Remark 3.1, Proposition 4.1, of
Sections 1–5 and their subsections, of all numbered equations ((1.1)–(1.5), (2.1), (2.2), (3.1)–(3.17), (4.1)), of
Tables 1–5 and of Figures 1–3 is unchanged. New: Lemma 2.3 (no new numbered equation). Section 4.1 has a new title
("The search for weights") and new content; Table 3 and Figure 2 have new content.

**1. Positive weight on patterns that cannot be switched (M125–138) — confirmed, and wider than the three examples.**
`chen_short_small_lp.py` of 2026-12-28 priced only the patterns of numerical mass > 1e-13 and accepted a band
starting at c_sw − 1e-9 as switchable. Checked in exact rational arithmetic against the archived solutions: every row
of the two blocks with Wu's theorem except θ = 0.972 violated Definition 1 (problem A: 20, 21, 1, 19, 28, 27, 101
forbidden patterns with W_P > 0 at θ = 0.970, 0.969, 0.9685, 0.968, 0.965, 0.962, 0.960; problem B: 28, 24, 97, 3, 4,
3, 3, 3, 3). The block under Hypothesis M has no forbidden pattern and was not affected.

**2. The constraints are now imposed exactly (M525–531).** Band edges are rational; all realisable patterns of rank
≥ 3 whose largest band starts at or below c_sw are enumerated with `Fraction`s (strict comparison, boundary patterns
included, independent of the masses) and enter the programme as rows W_P ≤ 0; after the solver returns, W_P is
evaluated exactly on all of them and φ is raised by ~7e-13 on the low bands so that W_P ≤ −1e-12 holds exactly. The
reviewer's five numbers are reproduced by the new code: old grid, θ = 0.969: +0.030116 → −0.030531 (21 rows);
0.9685: +0.014122 → +0.006845 (1 row); problem B, 0.955: +0.144212 → +0.057039 (28 rows); threshold edge moved by
1/2000: +0.024975 and +0.141149 (the first of these two is the grid α0 = λ/6.5, band width 0.02 of the new family and
is in section 2 of the log; the second has bands of width 0.03, which the new family does not use, and was checked
separately). Section 4 of the log gives the comparison for all 17 rows of the two old scans with Wu's theorem:

```
problem  θ       old value   forbidden   with W_P > 0 in the old   same grid, constraints
                 (priced)    patterns    solution (largest W_P)    of Definition 1 imposed
A        0.972   +0.12430        0          0                      +0.12430
A        0.970   +0.06182       20         20  (17.885)            +0.00139
A        0.969   +0.03012       21         21  (17.714)            -0.03053
A        0.9685  +0.01412        1          1  (17.540)            +0.00684
A        0.968   -0.01174       19         19  (13.722)            -0.06267
A        0.965   -0.13992       30         28  (11.635)            -0.29708
A        0.962   -0.28807       29         27  ( 9.666)            -0.40360
A        0.960   -0.39078      123        101  ( 7.510)            -0.47035
B (Wu)   0.960   +0.29063       31         28  ( 6.360)            +0.14177
B (Wu)   0.955   +0.14421       28         24  ( 5.091)            +0.05704
B (Wu)   0.950   -0.00790      121         97  ( 2.885)            -0.02123
B (Wu)   0.945   -0.10282      112          3  ( 0.140)            -0.10582
B (Wu)   0.941   -0.17135      109          4  ( 0.140)            -0.17440
B (Wu)   0.938   -0.22651      303          3  ( 0.153)            -0.22903
B (Wu)   0.935   -0.27966      297          3  ( 0.153)            -0.28219
B (Wu)   0.932   -0.33363      288          3  ( 0.153)            -0.33617
B (Wu)   0.930   -0.37006      281          3  ( 0.153)            -0.37261
```

A negative value in the last column is a statement about that one old grid. The grids of the new search are
different (edge at the first multiple of 1/2000 above c_sw, more values of α0, finer bands), and the new table is
positive at 0.969 and 0.9685.

**3. Scope of the statements about the search (M547–573, M203, M52).** The table and Figure 2 were recomputed on a
declared family of grids (item 3 above), and every sentence about "where the programme stops" is now restricted to
the grids that were tried. The old sentences "the programme is positive only for θ ≥ 0.955" and "the method does not
reach 0.96 or 0.93" are withdrawn. The new search itself shows why: with more values of α0 the block "problem B, Wu
only" is positive at 0.950 and 0.9475 (old table: negative at 0.950), and with finer bands the value at θ = 0.937
under Hypothesis M changes sign. The draft now says that 0.968 in problem A is left undecided by the search, and
that for 0.960 and 0.930 there is evidence but no proof (Section 5). Table 3 lists for each row the grid (α0, band
width, number of bands), the number of patterns in the switched term, the number of forbidden rows and the largest
W_P on them returned by the solver; the JSON lists every grid with its edges as fractions.

**4. Independent check of the explicit weight (M600–635) — no change needed.** The review re-enumerated the patterns
of W* with denominator 2000 (144 < 155 < 156; one forbidden pattern, 13 × band 0, W* = −9/4; 5347 interior patterns,
3235 positive; six boundary patterns, all positive and switchable) and checked 0.018911 − 0.0009 ≥ 0.018 and
0.018/3 = 0.006. The draft now says in the abstract, after the proof of Theorem 1.2, in Sections 4.1, 4.2 and 5 that
this proof does not use the search. The new search script, which shares no code with the enclosure script, finds the
same single forbidden pattern and the float value 0.02199.

**5. Short-interval mean value theorem (M281–306).** (a) Uniformity in the coefficient: the proof applies Lemma 2.2 to
indicator functions g_j that change with N, and the old text only asserted that the implied constant depends on g
through Σ g²/k. New **Lemma 2.3** derives the uniform form for |g| ≤ 1 from the quoted statement for one function at
a time by the uniform boundedness principle (as Paper 12 does for the Pan–Ding theorem); it uses that the quoted
statement holds for every bounded g with the same B = B(A, 1). Section 3.3 now cites Lemma 2.3. (b) Problem A has
room in the exponent (support ≤ N^0.922, β = 0.92225 < 0.9225; prime number theorem range 0.9256): unchanged.
(c) Problem B: the gap 0.0805 and both parts of Hypothesis M are stated wherever 0.939 occurs. (d) **Wu's 1993 paper
was still not read**; this remains open point 2.

**Cross-references to Paper 12** (now commit c761c72, 23 pp.): Proposition 3.6 → 3.7 ((L1)–(L3) at level 1/2),
Lemma 3.5 and Proposition 3.7 → Lemma 3.6 and Proposition 3.8 (sums over primes; switching), §3.4 → Lemma 3.3 and
(3.10) (evaluation of V(w)); the bibliography entry names the commit.

**Programs.** `chen_short_small_lp.py` rewritten (see Files); `make_paper13_figures.py` adapted (Figure 2: one dot
per grid; Figure 3: the weight found at 0.969); `verify_short_small_enclosure.py` and its four output files are
unchanged (re-run on 2026-12-30 in a separate directory: both meshes reproduce the archived logs and JSON files
apart from the run-time line). Calibration numbers of Table 2 are unchanged (0.9311, 0.6895,
+0.135 / −0.071 / −0.217, 0.9760, −0.043 / −0.133 / −0.208).

**How the linear programme is solved now.** The programme has one row for each pattern (up to 5·10^5 on the finest
grids). On that form HiGHS (through scipy 1.13.1) did not finish within the time limit on two test grids of band
width 0.015: problem A, θ = 0.970, α0 = λ/6.7 (92,591 patterns): dual simplex, 240 s; problem A, θ = 0.969,
α0 = λ/6.2 (66,694 patterns): dual simplex and interior point, 180 s each. The search therefore solves the dual
programme (one row for each coefficient of the weight, one bounded column for each pattern; 1.0 s and 1.6 s on
these two grids) and reads the weight off from the multipliers. The number reported is not the optimal value returned by the solver but Λ
evaluated directly for the adjusted weight; over the 416 grids the two differ by at most 7e-12. On the grids where
both forms were solved they agree to 8 digits. Two complete runs of the final script (2026-12-30, 1008 s and
1036 s) gave the same JSON apart from the two timing fields and the same log apart from the timings.

**Not done.** Wu 1993 not read. No enclosure for any weight other than W* (so no claim at 0.9685, and none for small
primes with Wu's theorem alone). No band width below 0.01, no other rule for the band edges, no proof of any upper
bound for band weights.

## Change of 2027-01-01 (Zenodo DOI; file name, "draft" removed)

The reserved DOI 10.5281/zenodo.25868646 is added to the first-page footnote of the paper, after the address of the
repository. The paper is renamed from `paper13_chen_short_small_draft.tex/.pdf` to `paper13_chen_short_small.tex/.pdf`.
Two wordings on the first page follow the name: the date line reads "Preprint, 30 December 2026 --- not refereed"
(was "Draft of 30 December 2026 --- not refereed"), and the footnote reads "accompany this paper" (was "this
draft"). The paper is still not refereed, and the section "Open points before sending out" stands as written. No
statement, proof, number or program is changed: the text, the numbering, the programs and their logs are those of
commit 73900bb; 19 pp. Sections of this file written before this date say "draft" where the paper is meant.

## Change of 2027-01-01 (reference [5]: DOI of Paper 12)

The bibliography entry of Paper 12 (`\bibitem{P12}`, printed as [5]) is now in the usual form: "R. Chen, *Band
weights for Proposition (1+α): a linear programme, the transfer identity and a level-1/2 baseline*, preprint (2026),
Zenodo, https://doi.org/10.5281/zenodo.25868169." It no longer names the dates and the commit; they are recorded
here: the numbers of the statements of Paper 12 quoted in this paper are those of its commit c761c72 (text of
2026-12-30), and since that commit the source of Paper 12 has changed on its first page only (DOI in the footnote,
"this paper", status note moved to a footnote, date line removed; its commits 32c44e9, 8b60c2b, 8ff5685 and
93906b9; its page breaks moved by a few lines, and it is cited here by statement numbers only). The DOI of Paper 12 is reserved
(2027-01-01) and resolves once its record is published. Nothing else is changed in this paper; 19 pp.

## Change of 2027-01-01 (status note moved from the date line to a first-page footnote)

The line under the author now reads "Preprint, 30 December 2026" only. The status note that followed it there
("Theorem 1.2 rests on ... they are not bounds for the method") is a footnote to that line at the bottom of the first
page, below the footnote with the address, the repository and the DOI; it begins "Not refereed." and its wording is
otherwise unchanged. Pages 2–19 are as before. No statement, proof, number or program is changed; 19 pp. Where
earlier sections of this file say "date line", this footnote is meant.

## Change of 2027-01-01 (date line removed)

The line "Preprint, 30 December 2026" under the author is removed: the record at Zenodo states the type (preprint)
and the date of publication (2027-01-01). The status note ("Not refereed. Theorem 1.2 rests on ...") is now a
footnote to the title and is printed first at the bottom of the first page; the footnote with the address, the
repository and the DOI follows it. The wording of both is unchanged. The paper itself now carries no date; its text
is that of 2026-12-30 (commit 73900bb) with the first-page changes and the new form of reference [5] described
above. Pages 2–19 are as before; 19 pp. No statement, proof, number, numbering or program is changed. The same
change was made in Paper 12.
