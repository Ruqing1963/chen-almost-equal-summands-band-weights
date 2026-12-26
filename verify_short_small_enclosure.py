# -*- coding: utf-8 -*-
"""
verify_short_small_enclosure.py -- independent enclosure for Paper 13.

Shares no code with chen_short_small_lp.py.  For ONE explicit weight W* (rational band edges,
rational coefficients) it computes guaranteed bounds for

   Lambda(lam, K) = 4 A_-(lam/a0)/lam - sum_i phi_i U_i + sum psi_ij P_ij - K sum_{|P|>=3} mu_P [W_P]_+

   U_i  = int_band 4 A_+(max((lam-t)/a0,1))/(lam-t) dt/t,
   P_ij = int int 4 A_-((lam-u-v)/a0)/(lam-u-v) du dv/(uv),

for two sets of data:
   A      : theta = 0.969, lam = theta - 1/2, K = 4/(theta - 1/2)       (almost equal summands)
   B-cond : theta = 0.939, lam = theta/2,     K = 4 theta/(theta - 1/2)  (small primes; CONDITIONAL:
            it assumes that every pattern may be switched, Hypothesis M of the paper)
It also checks, in exact rational arithmetic, the admissibility condition of problem A:
every REALISABLE pattern (sum of lower band ends < 1 <= sum of upper band ends; this is the
condition for a squarefree n in (N/3, N) with that pattern to exist for arbitrarily large N)
whose largest band starts at or below c_sw = (5 - 5 theta)/2 has W_P <= 0.  The boundary
patterns (sum of upper ends = 1) have mass 0 but are included in this check.

Safe side of every term:
  * A_+, A_- : monotone step enclosures of the delay equations (mesh 1e-5);
  * U_i (upper), P_ij (lower): cellwise, each factor at its worst endpoint;
  * mu_P (upper): all variables but one on cells of width 1/NN (band edges are cell endpoints),
    the last variable eliminated exactly, 1/t_k at its largest possible value, every cell that
    may meet the last band counted.
Rounding (IEEE-754 binary64, round to nearest, u = 2^-53).  Every sum in this file has
non-negative terms.  If each of n such terms carries a relative error of at most 64 u and the
terms are added in ANY order (numpy's pairwise sums, cumulative sums, and the direct -- not FFT --
sums of products of np.convolve), the computed sum S' satisfies S'/G(n) <= S <= S' G(n) with
      G(n) = 1 + (n + 64) 2^-52 .
Each sum is moved by its own factor G(n) in the safe direction at the place where it is formed
(function note(); the largest factor per site is printed and stored), cell widths are entered as
exact quotients and never as differences of neighbouring grid points, and at the end every one of
the four terms is moved once more by 1 +- 1e-9 and the final combination, whose three additions of
numbers below 16 have absolute error below 1e-14, by 1e-12.  This is an enclosure with a-priori
rounding bounds, not an operation-by-operation interval computation.  Printed decimals are rounded
outwards (lower ends down, upper ends up).

It does NOT check the sieve inequality itself (Theorem 1.1 of the paper).  Single thread.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, json, math
from fractions import Fraction as Fr
from math import factorial, comb
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
import numpy as np

T0 = time.time()
BUDGET = {}


def G(n):
    return 1.0 + (n + 64) * 2.0 ** -52


def note(site, n):
    """rounding factor for a sum of n non-negative terms formed at `site`; the largest one is recorded"""
    g = G(n)
    if g - 1.0 > BUDGET.get(site, (0.0, 0))[0]:
        BUDGET[site] = (g - 1.0, int(n))
    return g


def dn(x, d=6):
    return str(Decimal(float(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_FLOOR))


def upw(x, d=6):
    return str(Decimal(float(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_CEILING))
HERE = os.path.dirname(os.path.abspath(__file__))
PAD = 1e-9
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


# ------------------------------------------------------------------ the weight (exact data)
UNIT = 2000
EDGE = [144, 156, 200, 268, 310, 367, 402, 626, 648, 2000]      # last band [648/2000, 1) is unmarked
PHI = [Fr(5, 8), Fr(5, 8), Fr(5, 8), Fr(5, 8), Fr(5, 8), Fr(1, 2), Fr(3, 8), Fr(3, 8), Fr(0)]
Q4, Q8 = Fr(1, 4), Fr(1, 8)
PSI = {(0, 0): Fr(1, 16), (0, 1): Q4, (0, 2): Q4, (0, 3): Q4, (0, 4): Q4, (0, 5): Q8,
       (1, 1): Q4, (1, 2): Q4, (1, 3): Q4, (1, 4): Q4, (1, 5): Q8,
       (2, 2): Q4, (2, 3): Q4, (2, 4): Q4, (2, 5): Q8,
       (3, 3): Q4, (3, 4): Q4}
A0 = Fr(EDGE[0], UNIT)
NB = len(EDGE) - 1
MULT = int(sys.argv[1]) if len(sys.argv) > 1 else 16
NN = UNIT * MULT

TH_A, TH_B = Fr(969, 1000), Fr(939, 1000)
DATA = {"A": {"theta": TH_A, "lam": TH_A - Fr(1, 2), "K": 4 / (TH_A - Fr(1, 2)), "csw": (5 - 5 * TH_A) / 2},
        "B-cond": {"theta": TH_B, "lam": TH_B / 2, "K": 4 * TH_B / (TH_B - Fr(1, 2)), "csw": None}}

say("weight W*: alpha0 = %s, band edges /2000 = %s" % (A0, EDGE))
say("           phi = %s" % [str(x) for x in PHI[:-1]])
say("           psi = %s" % {k: str(v) for k, v in PSI.items()})
for (i, j) in PSI:
    assert Fr(EDGE[i + 1] + EDGE[j + 1], UNIT) <= Fr(1, 2), "pair mark outside the support condition"

# ------------------------------------------------------------------ A_+ , A_- enclosures
N1 = 100000
SMAX = 7
npts = SMAX * N1 + 1
s = np.arange(npts) / N1
ApL = np.ones(npts); ApU = np.ones(npts)
AmL = np.zeros(npts); AmU = np.zeros(npts)


def step(lo_src, up_src, m, base_lo, base_up):
    # one layer [m, m+1] of A' = (other A)(s-1)/(s-1): cumulative sums of N1 cells added to the value at s = m
    i = np.arange(m * N1, (m + 1) * N1)
    lo = lo_src[i - N1] / (s[i + 1] - 1.0) / N1
    up = up_src[i + 1 - N1] / (s[i] - 1.0) / N1
    g = note("A+- layer: cumulative sum over one unit of s", N1 + 1)
    return (base_lo + np.cumsum(lo)) / g, (base_up + np.cumsum(up)) * g


for m in range(2, SMAX):
    lo, up = step(ApL, ApU, m, AmL[m * N1], AmU[m * N1])
    AmL[m * N1 + 1:(m + 1) * N1 + 1] = lo
    AmU[m * N1 + 1:(m + 1) * N1 + 1] = up
    if m >= 3:
        lo, up = step(AmL, AmU, m, ApL[m * N1], ApU[m * N1])
        ApL[m * N1 + 1:(m + 1) * N1 + 1] = lo
        ApU[m * N1 + 1:(m + 1) * N1 + 1] = up
say("check: A_-(4) in [%s, %s], exact log 3 = %.9f" % (dn(AmL[4 * N1], 9), upw(AmU[4 * N1], 9), math.log(3)))


def Ap_up(x):
    x = np.maximum(x, 1.0)
    return ApU[np.minimum(np.ceil(x * N1 * (1 + 1e-13)).astype(np.int64) + 1, npts - 1)]


def Ap_lo(x):
    x = np.maximum(x, 1.0)
    return ApL[np.maximum(np.floor(x * N1 * (1 - 1e-13)).astype(np.int64) - 1, 0)]


def Am_lo(x):
    return AmL[np.clip(np.floor(x * N1 * (1 - 1e-13)).astype(np.int64) - 1, 0, npts - 1)]


def Am_up(x):
    return AmU[np.clip(np.ceil(x * N1 * (1 + 1e-13)).astype(np.int64) + 1, 0, npts - 1)]


a0 = float(A0)

# ------------------------------------------------------------------ patterns (exact) and masses
LO = [e * MULT for e in EDGE[:-1]]
HI = [e * MULT for e in EDGE[1:]]
pats = []        # realisable, sum of upper ends > 1 (positive mass)
edge = []        # realisable, sum of upper ends = 1 (boundary patterns, mass 0)


def enum(i, cnt, smin, smax):
    # all multisets of bands with (sum of lower ends) < 1 are visited; the rank is then < 1/alpha0
    if i == NB:
        if sum(cnt) >= 3 and smin < NN <= smax:
            w = Fr(1) - sum(PHI[a] * cnt[a] for a in range(NB))
            for (a, b), v in PSI.items():
                w += v * (comb(cnt[a], 2) if a == b else cnt[a] * cnt[b])
            (pats if NN < smax else edge).append((tuple(cnt), w))
        return
    c = 0
    while smin + c * LO[i] < NN:
        cnt[i] = c
        enum(i + 1, cnt, smin + c * LO[i], smax + c * HI[i])
        c += 1
    cnt[i] = 0


enum(0, [0] * NB, 0, 0)
pos = [(c, w) for c, w in pats if w > 0]
say("patterns of rank >= 3 meeting sum t = 1: %d ; with W* > 0: %d ; max W* = %s ; max rank with W* > 0: %d"
    % (len(pats), len(pos), max(w for _, w in pos), max(sum(c) for c, _ in pos)))
say("boundary patterns of rank >= 3 (sum of upper band ends = 1, mass 0): %d ; with W* > 0: %d ; max rank %d"
    % (len(edge), sum(1 for _, w in edge if w > 0), max([sum(c) for c, _ in edge] + [0])))

KER = []
for i in range(NB):
    j = np.arange(LO[i], HI[i], dtype=np.float64)
    KER.append((1.0 / j, 1.0 / (j + 1.0)))
memo = {}


def prefix(cnt):
    if cnt in memo:
        return memo[cnt]
    top = max(i for i in range(NB) if cnt[i])
    rest = list(cnt); rest[top] -= 1; rest = tuple(rest)
    ku, kl = KER[top]
    if sum(rest) == 0:
        res = (LO[top], ku.copy(), kl.copy())
    else:
        off, au, al = prefix(rest)
        room = NN - (off + LO[top])
        if room < 0:
            res = (off + LO[top], np.zeros(1), np.zeros(1))
        else:
            g = note("pattern masses: one convolution (each entry a sum of products)", room + 1)
            au2 = np.convolve(au[:room + 1], ku[:room + 1])[:room + 1] * g
            al2 = np.convolve(al[:room + 1], kl[:room + 1])[:room + 1] / g
            res = (off + LO[top], au2, al2)
    memo[cnt] = res
    return res


def mass_bounds(cnt):
    k = sum(cnt)
    top = max(i for i in range(NB) if cnt[i])
    rest = list(cnt); rest[top] -= 1
    off, au, al = prefix(tuple(rest))
    J = off + np.arange(len(au))
    tmin = NN - J - (k - 1); tmax = NN - J
    hit = (tmax >= LO[top]) & (tmin < HI[top])
    up = float(np.sum(au[hit] * NN / np.maximum(tmin[hit], LO[top])))
    ins = (tmin >= LO[top]) & (tmax <= HI[top])
    lo = float(np.sum(al[ins] * NN / tmax[ins]))
    mult = 1
    for c in cnt:
        mult *= factorial(c)
    g = note("pattern masses: sum over the cells of the last variable", len(au))
    return lo / mult / g * (1 - PAD), up / mult * g * (1 + PAD)


m_up = m_lo = 0.0                      # sum mu_P [W_P]_+
by_rank = {}
for cnt, w in sorted(pos, key=lambda x: sum(x[0])):
    lo, up = mass_bounds(cnt)
    m_up += float(w) * up
    m_lo += float(w) * lo
    r = sum(cnt)
    by_rank[r] = by_rank.get(r, 0.0) + float(w) * up
g = note("pattern masses: sum over the patterns with W* > 0", len(pos))
m_up *= g * (1 + PAD); m_lo *= (1 - PAD) / g
say("largest rank of a prefix that was convolved: %d (at most %d convolutions in a chain)"
    % (max(sum(c) for c in memo), max(sum(c) for c in memo) - 1))
say("sum mu_P [W*_P]_+ in [%s, %s]   (cells 1/%d)" % (dn(m_lo, 7), upw(m_up, 7), NN))
say("   upper bound by rank: " + ", ".join("%d: %.5f" % (r, v) for r, v in sorted(by_rank.items())))

# ------------------------------------------------------------------ the two functionals
NT = 500
NPAIR = 1200
RES = {}
for name, d in DATA.items():
    lam, K = float(d["lam"]), float(d["K"])
    say("")
    say("[%s] theta = %s, lam = %s = %.6f, K = %s = %.6f" % (name, d["theta"], d["lam"], lam, d["K"], K))
    assert lam / a0 < SMAX and EDGE[-2] / UNIT < lam
    # admissibility (exact)
    if d["csw"] is not None:
        bad = []
        inad = []
        for cnt, w in pats + edge:              # all realisable patterns, boundary patterns included
            top = max(i for i in range(NB) if cnt[i])
            if not Fr(EDGE[top], UNIT) > d["csw"]:
                inad.append((cnt, w))
                if w > 0:
                    bad.append((cnt, w))
        ninad = len(inad)
        say("  c_sw = %s: %d realisable pattern(s) with largest band starting at or below c_sw: %s ; with W* > 0: %d  -> %s"
            % (d["csw"], ninad, ", ".join("%s with W* = %s" % (c, w) for c, w in inad), len(bad),
               "admissible" if not bad else "NOT ADMISSIBLE"))
        if bad:
            raise SystemExit("weight not admissible")
        d["inadmissible"] = [[list(c), str(w)] for c, w in inad]
    s0 = lam / a0
    root_lo = 4 * float(Am_lo(np.array([s0 * (1 - 1e-12)]))[0]) / lam * (1 - PAD)
    root_up = 4 * float(Am_up(np.array([s0 * (1 + 1e-12)]))[0]) / lam * (1 + PAD)
    marks_up = marks_lo = 0.0
    for i in range(NB - 1):
        k = np.arange(EDGE[i] * NT, EDGE[i + 1] * NT)
        a = k / (UNIT * NT); b = (k + 1) / (UNIT * NT)
        wc = 1.0 / (UNIT * NT)                  # exact cell width (not b - a: no cancellation)
        up = Ap_up((lam - a) / a0 * (1 + 1e-12)) * 4.0 / (lam - b) * (wc / a)
        lo = Ap_lo((lam - b) / a0 * (1 - 1e-12)) * 4.0 / (lam - a) * (wc / b)
        g = note("single marks: sum over the cells of one band", len(k))
        marks_up += float(PHI[i]) * float(np.sum(up)) * g * (1 + PAD)
        marks_lo += float(PHI[i]) * float(np.sum(lo)) / g * (1 - PAD)
    pairs_lo = pairs_up = 0.0
    for (i, j), psi in PSI.items():
        eu = np.linspace(EDGE[i] / UNIT, EDGE[i + 1] / UNIT, NPAIR + 1)
        ev = np.linspace(EDGE[j] / UNIT, EDGE[j + 1] / UNIT, NPAIR + 1)
        ul, uh = eu[:-1][:, None], eu[1:][:, None]
        vl, vh = ev[:-1][None, :], ev[1:][None, :]
        Lmin = lam - uh - vh; Lmax = lam - ul - vl
        hu = (EDGE[i + 1] - EDGE[i]) / (UNIT * NPAIR)      # exact cell widths
        hv = (EDGE[j + 1] - EDGE[j]) / (UNIT * NPAIR)
        lo = 4.0 * Am_lo(np.maximum(Lmin, 0) / a0 * (1 - 1e-12)) / Lmax * (hu / uh) * (hv / vh)
        up = 4.0 * Am_up(Lmax / a0 * (1 + 1e-12)) / np.maximum(Lmin, 1e-9) * (hu / ul) * (hv / vl)
        if i == j:
            iu, iv = np.indices(lo.shape)
            lo = np.where(iu < iv, lo, 0.0)
            up = np.where(iu <= iv, up, 0.0)
        g = note("pair marks: sum over the cells of one box", lo.size)
        pairs_lo += float(psi) * float(np.sum(lo)) / g * (1 - PAD)
        pairs_up += float(psi) * float(np.sum(up)) * g * (1 + PAD)
    marks_up *= (1 + PAD); marks_lo *= (1 - PAD)        # the sums over the bands / boxes (at most 17 terms)
    pairs_up *= (1 + PAD); pairs_lo *= (1 - PAD)
    sw_up = K * m_up * (1 + PAD); sw_lo = K * m_lo * (1 - PAD)
    L_lo = root_lo - marks_up + pairs_lo - sw_up - 1e-12
    L_up = root_up - marks_lo + pairs_up - sw_lo + 1e-12
    say("  root          in [%s, %s]" % (dn(root_lo), upw(root_up)))
    say("  single marks  in [%s, %s]" % (dn(marks_lo), upw(marks_up)))
    say("  pair marks    in [%s, %s]" % (dn(pairs_lo), upw(pairs_up)))
    say("  switched term in [%s, %s]" % (dn(sw_lo), upw(sw_up)))
    say("  Lambda(W*)    in [%s, %s]   -> %s" % (dn(L_lo), upw(L_up), "POSITIVE" if L_lo > 0 else "not decided"))
    RES[name] = {"theta": str(d["theta"]), "lam": str(d["lam"]), "K": str(d["K"]),
                 "root": [root_lo, root_up], "marks": [marks_lo, marks_up], "pairs": [pairs_lo, pairs_up],
                 "switched": [sw_lo, sw_up], "Lambda": [L_lo, L_up],
                 "Lambda_outward_6dp": [dn(L_lo), upw(L_up)],
                 "inadmissible_realisable_patterns": d.get("inadmissible")}
say("")
say("a-priori rounding factors G(n) - 1 = (n + 64) 2^-52, largest per site (binary64, u = 2^-53):")
for site, (v, n) in BUDGET.items():
    say("   %-66s n <= %8d   G - 1 = %.3e" % (site, n, v))
say("   final safety factor on each of the four terms: 1 +- %.0e ; final combination: -+ 1e-12" % PAD)
say("time %.1fs" % (time.time() - T0))
json.dump({"alpha0": str(A0), "edges_over_2000": EDGE, "phi": [str(x) for x in PHI],
           "psi": {"%d,%d" % k: str(v) for k, v in PSI.items()}, "cells": NN,
           "n_patterns": len(pats), "n_positive_patterns": len(pos), "mass_sum": [m_lo, m_up],
           "n_boundary_patterns": len(edge),
           "boundary_patterns": [[list(c), str(w)] for c, w in edge],
           "rounding_factors_minus_1": {k: {"value": v, "n": n} for k, (v, n) in BUDGET.items()},
           "results": RES, "seconds": time.time() - T0},
          open(os.path.join(HERE, "verify_short_small_enclosure_%d.json" % MULT), "w"), indent=1)
open(os.path.join(HERE, "verify_short_small_enclosure_%d.log" % MULT), "w", encoding="utf-8").write("\n".join(LOG) + "\n")
