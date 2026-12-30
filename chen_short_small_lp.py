# -*- coding: utf-8 -*-
"""
chen_short_small_lp.py  --  Paper 13: numerical SEARCH for band weights (single thread, floating point).

This script proves nothing and no statement of the paper depends on it.  Theorem 1.2 uses ONE explicit
weight W*; its admissibility (exact) and its value (enclosure) are established by the other script,
verify_short_small_enclosure.py, which shares no code with this one.

Problem A (almost equal summands):  N = p + P_2,  |p - N/2| <= N^theta.
Problem B (small primes):           N = p + P_2,  p <= N^theta.

Band weight on the N^alpha0-rough integers n = N - p (n_i = number of prime factors in band i):
        W(n) = 1 - sum_i phi_i n_i + sum_{i<=j} psi_ij (pairs),
        #{p : N - p = P_2}  >=  sum W(n) - sum_{Omega(n)>=3} [W(n)]_+ .
Units: H = C_N * #{p admissible} / log N.  With sieve level N^lam (root and marks) and switched
price K the functional is

   Lambda = 4 A_-(lam/a0)/lam - sum phi_i U_i + sum psi_ij P_ij - K sum_{|P|>=3} mu_P [W_P]_+ ,
   U_i  = int_band 4 A_+(max((lam-t)/a0,1))/(lam-t) dt/t ,
   P_ij = int int 4 A_-((lam-u-v)/a0)/(lam-u-v) du dv/(uv) .

   Problem A:  lam = theta - 1/2,  K = 4/(theta - 1/2),          c_sw = (5 - 5 theta)/2
   Problem B:  lam = theta/2,      K = 4 theta/(theta - 1/2),    c_sw = (5 - 5 theta)/2
(short-interval Bombieri--Vinogradov / Pan--Ding theorem of Wu: level theta - 1/2, coefficient
 variable up to N^beta, beta < (5 theta - 3)/2.)

THE CONSTRAINTS (Definition 1 of the paper; version of 30 December 2026).
A pattern P (multiset of bands) is realisable if  (sum of lower band ends) < 1 <= (sum of upper band
ends).  A realisable pattern of rank >= 3 whose largest band [e, e') has e <= c_sw cannot be switched,
and an admissible weight has W_P <= 0 on EVERY such pattern.  Here
  * the band edges of every grid are exact rational numbers,
  * these patterns are enumerated in exact rational arithmetic, whatever their numerical mass, with the
    strict comparison e > c_sw for "can be switched", the boundary patterns (upper sum = 1) included,
  * each of them is one inequality row  W_P <= 0  of the programme,
  * after the solver has returned, W_P is evaluated in exact rational arithmetic on all of them for the
    floating-point solution; phi is then raised by a common amount on the bands that start at or below
    c_sw until W_P <= -1e-12 on all of them (exact), and Lambda is recomputed for this weight.
So every row of section 2 comes with a weight that satisfies the pattern conditions of Definition 1
exactly.  Its VALUE is floating point: sieve functions by the trapezoidal rule with step 1e-3,
Gauss--Legendre integrals, pattern masses by discrete convolution on a mesh 1/2000 (patterns of
numerical mass <= 1e-13 are left out of the switched term; their number and total mass are printed).

The version of 28 December 2026 (commit 6dda5be) put a prohibitive price on the patterns of numerical
mass > 1e-13 only and accepted e >= c_sw - 1e-9.  Its solutions had W_P > 0 on patterns that cannot be
switched.  Section 4 recomputes those grids with and without the constraints.

THE GRIDS (section 2).  For every theta: alpha0 = lam/r for nine ratios r between 4.2 and 7.0 and, when
there is a threshold, the two values alpha0 = 1/(m+1) and alpha0 = tau for which no pattern is
forbidden, all with bands of width 0.02; then the three alpha0 with the largest values once more with
width 0.0125; then the best of these with width 0.01.  Up to 15 grids for each theta.

THE SOLVER.  The programme has one row for each pattern (up to 5e5 on the finest grids).  On some grids
with 7e4 to 9e4 patterns the dual simplex and the interior point solver of HiGHS (called through
scipy) did not finish within several minutes on this form.  In sections 2 and 3 the script therefore
solves the DUAL programme, which has one row for each coefficient of the weight, and reads
the weight off from the multipliers (Model.solve_dual).  The number that is printed is not the optimal
value returned by the solver but Lambda evaluated directly for the adjusted weight; the largest
difference between the two is printed at the end of section 2.

WHAT A ROW IS.  One grid and a floating-point value of Lambda for an admissible weight ON THAT GRID.
A negative row says nothing about other grids; the supremum over all band systems is not computed, and
finer bands change the values, mostly upwards (compare the three band widths).

Single thread.  Run time about 17 minutes.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, platform
from math import comb, factorial
from fractions import Fraction as Fr
import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack, hstack, identity

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []
BIG = 1.0e5
MARGIN = 1.0e-12                 # W_P <= -MARGIN on every forbidden pattern after the adjustment (exact)


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


def Q(x):
    """exact rational: a Fraction, an int, a decimal string, or the shortest decimal form of a float"""
    if isinstance(x, Fr):
        return x
    if isinstance(x, float):
        return Fr(repr(x))
    return Fr(x)


def fs(x):
    return "%d/%d" % (x.numerator, x.denominator)


# ---------------------------------------------------------------- sieve functions
DS = 1.0e-3
SMAX = 16.0
_n = int(round(SMAX / DS)) + 1
_k = int(round(1.0 / DS))
SG = np.arange(_n) * DS
AP = np.ones(_n)
AM = np.zeros(_n)
for i in range(2 * _k + 1, _n):
    AM[i] = AM[i - 1] + 0.5 * DS * (AP[i - 1 - _k] / SG[i - 1 - _k] + AP[i - _k] / SG[i - _k])
    if i > 3 * _k:
        AP[i] = AP[i - 1] + 0.5 * DS * (AM[i - 1 - _k] / SG[i - 1 - _k] + AM[i - _k] / SG[i - _k])


def Aplus(s):
    return np.interp(np.clip(s, 1.0, SMAX), SG, AP)


def Aminus(s):
    return np.interp(np.clip(s, 0.0, SMAX), SG, AM)


# ---------------------------------------------------------------- problems (exact data)
def params(problem, theta):
    """(lam, K, c_sw) as exact rationals: sieve level, switched price, switching threshold"""
    theta = Q(theta)
    c_sw = (5 - 5 * theta) / 2
    if problem == "A":
        return theta - Fr(1, 2), 4 / (theta - Fr(1, 2)), c_sw
    if problem == "B":
        return theta / 2, 4 * theta / (theta - Fr(1, 2)), c_sw
    if problem == "C":                      # classical Chen, level 1/2 (check against Paper 12)
        return Fr(1, 2), Fr(8), Fr(0)
    raise ValueError(problem)


# ---------------------------------------------------------------- grids
NG = 2000
H = 1.0 / NG
TOP = Fr(9, 25)


def threshold_edge(c_sw):
    """the smallest multiple of 1/2000 that is strictly larger than c_sw"""
    return Fr(math.floor(c_sw * NG) + 1, NG)


def make_grid(alpha0, c_sw, width):
    """exact band edges: alpha0 + k*width below 9/25, then 9/25, 1/2, 1; if c_sw >= alpha0 the edge
    threshold_edge(c_sw) replaces the nearest of the points alpha0 + k*width (k >= 1) when it is within
    0.4*width of it, and is inserted otherwise"""
    alpha0, c_sw, width = Q(alpha0), Q(c_sw), Q(width)
    pts = [alpha0]
    x = alpha0
    while x + width < TOP - Fr(2, 5) * width:
        x += width
        pts.append(x)
    fixed = [TOP, Fr(1, 2), Fr(1)]
    pts += fixed
    if c_sw >= alpha0:
        cs = threshold_edge(c_sw)
        near = min(pts, key=lambda p: abs(p - cs))
        if abs(near - cs) < Fr(2, 5) * width and near != alpha0 and near not in fixed:
            pts[pts.index(near)] = cs
        elif near != cs:
            pts.append(cs)
    return sorted(set(pts))


def make_edges_v1(alpha0, c_sw, coarse, top=0.36):
    """the grid of the version of 28 December 2026 (floating point, edge at the grid point >= c_sw);
    used in sections 1 and 4 only"""
    pts = [alpha0]
    x = alpha0
    while x + coarse < top - 0.4 * coarse:
        x += coarse
        pts.append(x)
    pts += [top, 0.5, 1.0]
    if c_sw > alpha0 + 1e-9:
        cs = math.ceil(c_sw * NG - 1e-9) / NG          # grid point >= c_sw
        near = min(pts, key=lambda p: abs(p - cs))
        if abs(near - cs) < 0.4 * coarse and near not in (alpha0, top, 0.5, 1.0):
            pts[pts.index(near)] = cs
        elif abs(near - cs) > 1e-12:
            pts.append(cs)
    return sorted(set(round(p, 10) for p in pts))


# ---------------------------------------------------------------- pattern masses (floating point)
def cell_masses(lo, hi):
    j0 = int(math.floor(lo / H + 1e-12))
    j1 = int(math.ceil(hi / H - 1e-12))
    a = np.maximum(np.arange(j0, j1) * H, lo)
    b = np.minimum(np.arange(j0 + 1, j1 + 1) * H, hi)
    return j0, np.log(b / a)


def enumerate_patterns(edges):
    """band multisets of rank >= 3 meeting sum t = 1, with mass int delta(1-sum t) prod dt/t / prod n_i!
    (numerical; patterns of mass <= 1e-13 are counted in `dropped` and left out)"""
    B = len(edges) - 1
    ker = [cell_masses(edges[i], edges[i + 1]) for i in range(B)]
    lo, hi = edges[:-1], edges[1:]
    pats, rank2 = [], {}
    dropped = [0, 0.0]

    def value_at_one(off, arr, i, k):
        j0, g = ker[i]
        tot = 0.0
        tgt = ((NG - k // 2, 1.0),) if k % 2 == 0 else ((NG - (k + 1) // 2, 0.5), (NG - (k - 1) // 2, 0.5))
        for J, wgt in tgt:
            ja = max(j0, J - off - (len(arr) - 1))
            jb = min(j0 + len(g) - 1, J - off)
            if jb >= ja:
                tot += wgt * float(np.dot(arr[J - off - jb: J - off - ja + 1][::-1], g[ja - j0: jb - j0 + 1]))
        return tot / H

    def dfs(start, counts, off, arr, smin, smax, k):
        for i in range(start, B):
            if smin + lo[i] > 1.0 + 1e-12:
                break
            counts[i] += 1
            if smax + hi[i] >= 1.0 - 1e-12:
                m = value_at_one(off, arr, i, k + 1)
                mult = 1
                for c in counts:
                    mult *= factorial(c)
                if m > 1e-13:
                    if k + 1 == 2:
                        rank2[tuple(counts)] = m / mult
                    else:
                        pats.append((tuple(counts), m / mult))
                elif m > 0 and k + 1 >= 3:
                    dropped[0] += 1
                    dropped[1] += m / mult
            if smin + 2 * lo[i] <= 1.0 + 1e-12 and i < B - 1:
                j0, g = ker[i]
                na = np.convolve(arr, g)
                noff = off + j0
                if noff + len(na) - 1 > NG:
                    na = na[: NG - noff + 1]
                if len(na):
                    dfs(i, counts, noff, na, smin + lo[i], smax + hi[i], k + 1)
            counts[i] -= 1

    for i in range(B - 1):
        counts = [0] * B
        counts[i] = 1
        j0, g = ker[i]
        dfs(i, counts, j0, g.copy(), lo[i], hi[i], 1)
    return pats, rank2, dropped


# ---------------------------------------------------------------- forbidden patterns (exact)
def forbidden_patterns(E, c_sw):
    """All realisable patterns of rank >= 3 that cannot be switched (Definition 1), exactly:
    multisets of bands with (sum of lower ends) < 1 <= (sum of upper ends) whose largest band [e, e')
    has e <= c_sw.  Then every band of the pattern starts at or below c_sw.  Returns (number of bands
    that start at or below c_sw, list of count vectors over these bands)."""
    L = sum(1 for i in range(len(E) - 1) if E[i] <= c_sw)
    out = []
    cnt = [0] * L

    def rec(i, smin, smax, k):
        if i == L:
            if k >= 3 and smin < 1 <= smax:
                out.append(tuple(cnt))
            return
        c = 0
        while smin + c * E[i] < 1:
            cnt[i] = c
            rec(i + 1, smin + c * E[i], smax + c * E[i + 1], k + c)
            c += 1
        cnt[i] = 0

    if L:
        rec(0, Fr(0), Fr(0), 0)
    return L, out


def gl_nodes(a, b, n=24):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


class Model:
    """One problem on one grid.  E: exact band edges e_0 < ... < 1 (the last band is never marked).
    c_sw: None (the value of Definition 1) or an exact rational (0: every pattern may be switched,
    Hypothesis M).  a0: float sifting exponent if it differs from float(E[0]) (section 4 only)."""

    def __init__(self, problem, theta, E, c_sw=None, a0=None):
        self.problem, self.theta = problem, Q(theta)
        lam, K, csw = params(problem, self.theta)
        self.lam_x, self.K_x = lam, K
        self.csw_x = csw if c_sw is None else Q(c_sw)
        self.lam, self.K, self.csw = float(lam), float(K), float(self.csw_x)
        self.E = [Q(x) for x in E]
        e = self.edges = [float(x) for x in self.E]
        self.a0 = float(self.E[0]) if a0 is None else a0
        self.B = len(e) - 1
        self.M = self.B - 1                      # the last band is never marked
        self.root = 4.0 * float(Aminus(self.lam / self.a0)) / self.lam
        self.U = np.full(self.M, BIG)
        for i in range(self.M):
            if self.E[i + 1] <= lam - Fr(1, 50):
                t, w = gl_nodes(e[i], e[i + 1], 48)
                L = self.lam - t
                self.U[i] = float(np.sum(w * 4.0 * Aplus(L / self.a0) / L / t))
        self.nmark = int(np.sum(self.U < BIG))
        self.pairs, self.P = [], []
        for i in range(self.M):
            for j in range(i, self.M):
                if self.E[i + 1] + self.E[j + 1] <= Fr(1, 2):
                    v = self.pair_lower(i, j)
                    if v > 1e-7:
                        self.pairs.append((i, j))
                        self.P.append(v)
        self.P = np.array(self.P)
        self.npair = len(self.pairs)
        self.nvar0 = self.M + self.npair
        self.pats, self.rank2, self.dropped = enumerate_patterns(e)
        top = [max(i for i, c in enumerate(cn) if c) for cn, _ in self.pats]
        self.adm = np.array([self.E[i] > self.csw_x for i in top], dtype=bool)          # Definition 1, exact
        self.adm_v1 = np.array([e[i] >= self.csw - 1e-9 for i in top], dtype=bool)      # 28 December 2026
        self.mass = np.array([m for _, m in self.pats])
        self.Apat = self._rows([cn for cn, _ in self.pats])
        self.npats = len(self.pats)
        self.pats = None                         # the list is large on the fine grids and is not needed any more
        self.L, self.forb = forbidden_patterns(self.E, self.csw_x)
        self.Aforb = self._rows(self.forb)

    def pair_lower(self, i, j):
        e = self.edges
        u, wu = gl_nodes(e[i], e[i + 1], 20)
        v, wv = gl_nodes(e[j], e[j + 1], 20)
        Ug, Vg = np.meshgrid(u, v, indexing="ij")
        L = self.lam - Ug - Vg
        Ls = np.where(L > 1e-9, L, 1.0)
        val = np.where(L > 1e-9, 4.0 * Aminus(Ls / self.a0) / Ls, 0.0) / (Ug * Vg)
        tot = float(np.sum(np.outer(wu, wv) * val))
        return 0.5 * tot if i == j else tot

    def _rows(self, counts):
        """matrix of the linear forms W_P - 1 = -sum n_i phi_i + sum psi_ij (pairs) for the given patterns"""
        M = self.M
        pidx = {pr: q for q, pr in enumerate(self.pairs)}
        rows, cols, vals = [], [], []
        for r, cn in enumerate(counts):
            nz = [i for i in range(min(M, len(cn))) if cn[i]]
            for i in nz:
                rows.append(r); cols.append(i); vals.append(-float(cn[i]))
            for a, i in enumerate(nz):
                if (i, i) in pidx and cn[i] >= 2:
                    rows.append(r); cols.append(M + pidx[(i, i)]); vals.append(float(comb(cn[i], 2)))
                for j in nz[a + 1:]:
                    if (i, j) in pidx:
                        rows.append(r); cols.append(M + pidx[(i, j)]); vals.append(float(cn[i] * cn[j]))
        return csr_matrix((vals, (rows, cols)), shape=(len(counts), self.nvar0))

    def pattern_weights(self, phi, psi):
        return 1.0 + self.Apat @ np.concatenate([phi, psi])

    def forbidden_max(self, phi, psi):
        """largest W_P over the forbidden patterns, in exact rational arithmetic for the given floats"""
        if not self.forb:
            return None
        ph = [Fr(float(x)) for x in phi[:self.L]]
        ps = [((i, j), Fr(float(x))) for (i, j), x in zip(self.pairs, psi) if j < self.L and x != 0.0]
        best = None
        for cn in self.forb:
            w = Fr(1)
            for i in range(self.L):
                if cn[i]:
                    w -= cn[i] * ph[i]
            for (i, j), x in ps:
                w += (comb(cn[i], 2) if i == j else cn[i] * cn[j]) * x
            if best is None or w > best:
                best = w
        return best

    def value_fixed(self, phi, psi):
        """floating-point value of Lambda for a given weight (switched term over the patterns of Definition 1)"""
        Wp = self.pattern_weights(phi, psi)
        return (self.root - float(phi @ np.where(phi > 0, self.U, 0.0)) + (float(psi @ self.P) if len(psi) else 0.0)
                - self.K * float(self.mass[self.adm] @ np.maximum(Wp[self.adm], 0)))

    def solve(self, pairs_on=True, v1=False, method="highs-ds"):
        """The programme in its primal form, one row for each pattern (sections 1 and 4).
        v1 = False: the programme of Definition 1 (one row W_P <= 0 for every forbidden pattern).
        v1 = True : the programme of 28 December 2026 (prohibitive price, patterns of positive numerical mass only)."""
        M, npair = self.M, self.npair
        if v1:
            sel = np.arange(self.npats)
            price = np.where(self.adm_v1, self.K * self.mass, BIG)
        else:
            sel = np.flatnonzero(self.adm)
            price = self.K * self.mass[sel]
        R = len(sel)
        A = hstack([self.Apat[sel], -identity(R, format="csr")], format="csr")
        if not v1 and self.forb:
            A = vstack([A, hstack([self.Aforb, csr_matrix((len(self.forb), R))], format="csr")], format="csr")
        c = np.concatenate([self.U, -self.P, price])
        bounds = ([(0, 4 if u < BIG else 0) for u in self.U] + [(0, 4 if pairs_on else 0)] * npair
                  + [(0, None)] * R)
        res = linprog(c, A_ub=A, b_ub=-np.ones(A.shape[0]), bounds=bounds, method=method)
        self.method_used = "primal, " + method
        if res.status != 0:
            raise RuntimeError(res.message)
        return self.root - res.fun, res.x[:M].copy(), res.x[M:M + npair].copy()

    def solve_dual(self):
        """The programme of Definition 1, solved through its dual.

        Primal:  min  c.x + sum_P p_P s_P   subject to  a_P.x - s_P <= -1 (switched patterns, p_P = K mu_P),
                 a_F.x <= -1 (forbidden patterns),  0 <= x <= 4,  s >= 0,
        where x = (phi, psi) on the bands and pairs that may carry marks, c = (U, -P), W_P = 1 + a_P.x.
        Dual:    max  sum_P y_P + sum_F z_F - 4 sum_i w_i   subject to
                 -(A_S^T y)_i - (A_F^T z)_i - w_i <= c_i  for every i,   0 <= y_P <= p_P,  z, w >= 0.
        The dual has one row for each coefficient of the weight (fewer than 200) and one bounded column
        for each pattern; the dual simplex method solves it in seconds where the primal form, with one
        row for each pattern, can stall.  The weight x is read off from the multipliers of the rows.
        Nothing is taken on trust from this step: the caller evaluates Lambda directly for the weight
        that is returned, and prints the difference from the optimal value of the programme."""
        free = np.flatnonzero(np.concatenate([self.U < BIG, np.ones(self.npair, dtype=bool)]))
        n0 = len(free)
        cx = np.concatenate([self.U, -self.P])[free]
        sel = np.flatnonzero(self.adm)
        price = self.K * self.mass[sel]
        R, F = len(sel), len(self.forb)
        blocks = [-(self.Apat[sel][:, free]).T.tocsr()]
        if F:
            blocks.append(-(self.Aforb[:, free]).T.tocsr())
        blocks.append(-identity(n0, format="csr"))
        A = hstack(blocks, format="csr")
        obj = np.concatenate([-np.ones(R + F), 4.0 * np.ones(n0)])
        bounds = np.column_stack([np.zeros(R + F + n0), np.concatenate([price, np.full(F + n0, np.inf)])])
        res = linprog(obj, A_ub=A, b_ub=cx, bounds=bounds, method="highs-ds")
        if res.status != 0:
            raise RuntimeError(res.message)
        x = np.zeros(self.nvar0)
        x[free] = -res.ineqlin.marginals
        self.method_used = "dual, highs-ds"
        return self.root + res.fun, x[:self.M].copy(), x[self.M:].copy()

    def solve_exact_constraints(self, method="highs-ds"):
        """solve, then make the conditions of Definition 1 hold exactly; returns a dict.
        method: "dual" (solve_dual), or a method of solve().
        The coefficients are first cut off at 0 (phi, psi >= 0, and phi = 0 on the bands without marks);
        then phi is raised on the bands that start at or below c_sw until W_P <= -MARGIN on every
        forbidden pattern, in exact rational arithmetic; then Lambda is evaluated for this weight."""
        v_lp, phi, psi = self.solve_dual() if method == "dual" else self.solve(method=method)
        phi = np.where(self.U < BIG, np.maximum(phi, 0.0), 0.0)
        psi = np.maximum(psi, 0.0)
        raw = self.forbidden_max(phi, psi)
        shift = 0.0
        final = raw
        if raw is not None and raw > -Fr(MARGIN):
            eps = (max(float(raw), 0.0) + 2.0 * MARGIN) / 3.0
            for _ in range(60):
                ph2 = phi.copy()
                ph2[:self.L] += eps
                final = self.forbidden_max(ph2, psi)
                if final <= -Fr(MARGIN):
                    phi, shift = ph2, eps
                    break
                eps *= 2.0
            else:
                raise RuntimeError("could not make the weight admissible")
        return {"C_solver": v_lp, "C": self.value_fixed(phi, psi), "phi": phi, "psi": psi,
                "viol_solver": None if raw is None else float(raw), "shift": shift,
                "max_forbidden_W": None if final is None else float(final), "method": self.method_used}


def describe(m, phi, psi):
    """three lines of text: the four terms of Lambda, the single marks and the pair marks of a weight"""
    Wp = m.pattern_weights(phi, psi)
    sw = m.K * float(m.mass[m.adm] @ np.maximum(Wp[m.adm], 0))
    return ["    balance: root %.4f - marks %.4f + pairs %.4f - switched %.4f ; switched patterns %d, max W %.3f"
            % (m.root, float(phi @ np.where(phi > 0, m.U, 0.0)), float(psi @ m.P) if len(psi) else 0.0, sw,
               int(m.adm.sum()), float(Wp[m.adm].max())),
            "    phi: " + "  ".join("[%.4f,%.4f) %.3f" % (m.edges[i], m.edges[i + 1], phi[i])
                                    for i in range(m.M) if phi[i] > 1e-9),
            "    psi: " + ", ".join("(%d,%d) %.3f" % (i, j, x) for (i, j), x in zip(m.pairs, psi) if x > 1e-9)]


# ---------------------------------------------------------------- the family of grids of the search
RATIOS = tuple(Fr(x) for x in ("4.2", "4.6", "5.0", "5.4", "5.8", "6.2", "6.5", "6.7", "7.0"))
WIDTH = Fr(1, 50)               # pass 1: every alpha0 of the family, band width 0.02
WIDTH_2 = Fr(1, 80)             # pass 2: the three alpha0 with the largest values of pass 1, band width 0.0125
WIDTH_3 = Fr(1, 100)            # pass 3: the alpha0 with the largest value of pass 2, band width 0.01
DIFF = [0.0]                    # largest |optimal value of the programme - Lambda recomputed for the adjusted weight|


def grid_family(problem, theta, width, c_sw=None):
    """[(label, alpha0)]: alpha0 = lam/r for the nine ratios r above, and, if there is a threshold, the
    two choices of alpha0 for which no pattern is forbidden: alpha0 = 1/(m+1) with m the largest
    integer such that m*tau < 1 (tau = threshold edge), and alpha0 = tau."""
    lam, K, csw = params(problem, theta)
    if c_sw is not None:
        csw = Q(c_sw)
    fam = [("lam/%s" % float(r), lam / r) for r in RATIOS]
    if csw > 0:
        tau = threshold_edge(csw)
        m = math.ceil(1 / tau) - 1
        if Fr(1, m + 1) < tau:
            fam.append(("1/%d" % (m + 1), Fr(1, m + 1)))
        fam.append(("tau", tau))
    seen, out = set(), []
    for lab, a in fam:
        if a not in seen:
            seen.add(a)
            out.append((lab, a))
    return out


if __name__ == "__main__":
    OUT = {"note": "floating-point search on finitely many grids; not a certificate; no statement of the paper depends on it",
           "version": "30 December 2026: forbidden patterns enumerated exactly and imposed as inequality rows",
           "environment": {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
                           "platform": platform.platform()},
           "A": {}, "B": {}}
    say("chen_short_small_lp.py, version of 30 December 2026 ; Python %s, numpy %s, scipy %s (HiGHS), %s"
        % (sys.version.split()[0], np.__version__, scipy.__version__, platform.platform()))
    say("solver: dual simplex; sections 1 and 4 on the programme with one row for each pattern, sections 2 and 3 on its dual")
    say("floating-point SEARCH on finitely many grids; not a certificate; no statement of the paper depends on it")
    say("=" * 100)
    say("1. Calibration")
    say("=" * 100)
    ed = make_edges_v1(1 / 13.27, 0.0, 0.03)
    m = Model("C", 1, ed, a0=1 / 13.27)
    v, phi, psi = m.solve()
    say("  classical Chen, level 1/2, alpha0 = 1/13.27: LP constant %.4f   (Paper 12, other bands: 0.9385)" % v)
    OUT["check_paper12"] = v

    def three_term(prob, th, ratios=(4.6, 5.0, 5.4, 5.8)):
        lam = float(params(prob, th)[0])
        bestv = None
        for r in ratios:
            a0 = lam / r
            ed = sorted(set([round(a0, 10), round(1 / 3, 10), 0.5, 1.0]
                            + [round(a0 + 0.03 * k, 10) for k in range(1, 12) if a0 + 0.03 * k < 0.31]))
            mm = Model(prob, th, ed, c_sw=0, a0=a0)
            ph = np.array([0.5 if ed[i + 1] <= 1 / 3 + 1e-9 else 0.0 for i in range(mm.M)])
            val = mm.value_fixed(ph, np.zeros(mm.npair))
            if bestv is None or val > bestv[0]:
                bestv = (val, r)
        return bestv

    v, r = three_term("C", 1.0, (5.0,))
    say("  classical Chen, weight 1/2 below N^(1/3), alpha0 = 1/10: %.4f   (Halberstam--Richert: 0.689)" % v)
    OUT["check_HR"] = v
    say("  three-term weight (1/2 below N^(1/3), no pair marks, every pattern switched) at the exponents of the literature:")
    OUT["three_term"] = []
    for prob, th, who in (("A", 0.98, "Ross 1978"), ("A", 0.974, "Wu 1993"), ("A", 0.971, "Wu 2004"),
                          ("A", 0.97, "Cai 2008"), ("B", 0.95, "Cai 2002"), ("B", 0.945, "Li--Cai 2011"),
                          ("B", 0.941, "Cai 2015")):
        v, r = three_term(prob, th)
        say("    problem %s, theta = %.3f (%s): %+.4f   (alpha0 = level/%.1f)" % (prob, th, who, v, r))
        OUT["three_term"].append({"problem": prob, "theta": th, "source": who, "value": v})
    lo, hi = 0.96, 0.99
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        if three_term("A", mid, (5.4,))[0] > 0:
            hi = mid
        else:
            lo = mid
    say("    zero of the three-term functional for problem A: theta = %.4f" % hi)
    OUT["three_term_zero_A"] = hi

    say("")
    say("=" * 100)
    say("2. Search: the linear programme of Definition 1 (single + pair marks) on a family of grids")
    say("=" * 100)
    say("  grid: alpha0, alpha0 + k*width (below 9/25), 9/25, 1/2, 1 ; threshold edge tau = smallest multiple of 1/2000 above c_sw")
    say("  family: alpha0 = lam/r for nine ratios r, and (if there is a threshold) alpha0 = 1/(m+1) and alpha0 = tau, all with width %.4f ;"
        % float(WIDTH))
    say("          then the three alpha0 with the largest values once more with width %.4f ; then the best of these with width %.4f"
        % (float(WIDTH_2), float(WIDTH_3)))
    say("  each programme is solved through its dual (dual simplex); the value printed is Lambda evaluated directly for the weight")
    say("  columns: alpha0 ; band width ; markable bands ; switched patterns (numerical mass > 1e-13) ; forbidden patterns (exact, one row each) ;")
    say("           largest W_P on a forbidden pattern as returned by the solver / after the adjustment (exact) ; value of Lambda")

    def scan(prob, thetas, width, c_sw, tag, title):
        say("")
        say(title)
        rows = []
        for th in thetas:
            theta = Q(th)
            lam, K, csw = params(prob, theta)
            if c_sw is not None:
                csw = Q(c_sw)
            say("  theta = %s  level %.4f  K = %.4f  c_sw = %s%s"
                % (th, float(lam), float(K), ("%.5f" % float(csw)) if csw > 0 else "none",
                   ("  tau = %s = %.4f" % (fs(threshold_edge(csw)), float(threshold_edge(csw)))) if csw > 0 else ""))
            grids, best = [], None

            def one(lab, a0, w):
                t0 = time.time()
                E = make_grid(a0, csw, w)
                m = Model(prob, theta, E, c_sw=c_sw)
                s = m.solve_exact_constraints(method="dual")
                DIFF[0] = max(DIFF[0], abs(s["C"] - s["C_solver"]))
                g = {"grid": lab, "alpha0": fs(a0), "alpha0_float": float(a0), "width": fs(w), "width_float": float(w),
                     "edges": [fs(x) for x in E], "method": s["method"],
                     "bands": m.M, "markable_bands": m.nmark, "bands_at_or_below_c_sw": m.L,
                     "switched_patterns": int(m.adm.sum()), "dropped_patterns": m.dropped[0],
                     "dropped_mass": m.dropped[1], "forbidden_patterns": len(m.forb),
                     "viol_solver": s["viol_solver"], "shift": s["shift"], "max_forbidden_W": s["max_forbidden_W"],
                     "C": s["C"], "C_solver": s["C_solver"]}
                say("    alpha0 = %-9s = %.5f  width %.4f  bands %2d  switched %6d  forbidden %5d  max W forb %s / %s  C = %+.5f  (%.0fs)"
                    % (lab, float(a0), float(w), m.nmark, g["switched_patterns"], len(m.forb),
                       "    -    " if s["viol_solver"] is None else "%+.1e" % s["viol_solver"],
                       "    -    " if s["max_forbidden_W"] is None else "%+.1e" % s["max_forbidden_W"],
                       s["C"], time.time() - t0))
                grids.append(g)
                return g, m, s

            fam = grid_family(prob, theta, width, c_sw)
            for lab, a0 in fam:                        # pass 1: all alpha0, band width WIDTH
                cand = one(lab, a0, width)
                if best is None or cand[0]["C"] > best[0]["C"]:
                    best = cand
            g1 = best[0]
            a_all = [x["alpha0_float"] for x in grids]
            inner = min(a_all) < g1["alpha0_float"] < max(a_all)
            g2 = None
            for x in sorted(grids, key=lambda x: -x["C"])[:3]:      # pass 2: the three best alpha0, WIDTH_2
                cand = one(x["grid"], Fr(x["alpha0"]), WIDTH_2)
                if g2 is None or cand[0]["C"] > g2["C"]:
                    g2 = cand[0]
                if cand[0]["C"] > best[0]["C"]:
                    best = cand
            cand = one(g2["grid"], Fr(g2["alpha0"]), WIDTH_3)      # pass 3: the best alpha0 of pass 2, WIDTH_3
            g3 = cand[0]
            if g3["C"] > best[0]["C"]:
                best = cand
            g, m, s = best
            say("    largest value at theta = %s: C = %+.5f on the grid alpha0 = %s, width %.4f ; by width: %.4f: %+.5f at alpha0 = %s (%s) ; %.4f: %+.5f at alpha0 = %s ; %.4f: %+.5f at alpha0 = %s ; smallest value: %+.5f"
                % (th, g["C"], g["grid"], g["width_float"], float(width), g1["C"], g1["grid"],
                   "inside the range of alpha0 that was tried" if inner else "AT AN END of the range of alpha0 that was tried",
                   float(WIDTH_2), g2["C"], g2["grid"], float(WIDTH_3), g3["C"], g3["grid"], min(x["C"] for x in grids)))
            row = {"theta": float(theta), "theta_exact": fs(theta), "level": float(lam), "K": float(K),
                   "c_sw": float(csw), "c_sw_exact": fs(csw),
                   "threshold_edge": fs(threshold_edge(csw)) if csw > 0 else None,
                   "best_grid": g["grid"], "best_width": g["width_float"], "best_inside_range": bool(inner),
                   "C_by_width": [[float(width), g1["C"], g1["grid"]], [float(WIDTH_2), g2["C"], g2["grid"]],
                                  [float(WIDTH_3), g3["C"], g3["grid"]]],
                   "C_min_family": min(x["C"] for x in grids),
                   "alpha0": g["alpha0_float"], "alpha0_exact": g["alpha0"], "bands": g["markable_bands"],
                   "patterns": g["switched_patterns"], "forbidden_patterns": g["forbidden_patterns"],
                   "viol_solver": g["viol_solver"], "max_forbidden_W": g["max_forbidden_W"], "C": g["C"],
                   "edges": [float(x) for x in m.E], "edges_exact": g["edges"],
                   "phi": [float(x) for x in s["phi"]],
                   "psi": {"%d,%d" % pr: float(x) for pr, x in zip(m.pairs, s["psi"]) if x > 1e-9},
                   "grids": grids, "_desc": describe(m, s["phi"], s["psi"])}
            rows.append(row)
            del best, cand, m, s                       # the models of the fine grids are large
        pos = [r for r in rows if r["C"] > 0]
        if pos:
            b = min(pos, key=lambda r: r["theta"])
            say("  smallest theta of this list with a positive value on one of its grids: %s (grid alpha0 = %s, width %.4f)"
                % (b["theta_exact"], b["best_grid"], b["best_width"]))
            for line in b["_desc"]:
                say(line)
        else:
            say("  no theta of this list has a positive value on its grids")
        for r in rows:
            r["balance"] = r.pop("_desc")[0].strip()
        OUT[prob][tag] = rows

    scan("A", ["0.972", "0.970", "0.969", "0.9685", "0.968", "0.9675", "0.967", "0.965", "0.962", "0.960"], WIDTH, None,
         "scan", "Problem A, switching by Wu's theorem (largest prime factor above N^c_sw)")
    scan("B", ["0.960", "0.955", "0.9525", "0.950", "0.9475", "0.945", "0.941", "0.938", "0.935", "0.930"], WIDTH, None,
         "scan_wu", "Problem B, switching by Wu's theorem only")
    scan("B", ["0.941", "0.940", "0.939", "0.938", "0.937", "0.936", "0.935", "0.932", "0.930"], WIDTH, 0,
         "scan_hypM", "Problem B under Hypothesis M (every pattern switched: no forbidden pattern)")
    say("")
    say("  check of the dual formulation: over all grids of this section the optimal value of the programme and Lambda")
    say("  evaluated directly for the adjusted weight differ by at most %.1e" % DIFF[0])
    OUT["max_difference_programme_vs_direct_evaluation"] = DIFF[0]
    OUT["time_search_seconds"] = time.time() - T0

    say("")
    say("=" * 100)
    say("3. The explicit weight W* of the paper (floating-point value; the enclosure is in the other script)")
    say("=" * 100)
    EW = [Fr(x, 2000) for x in (144, 156, 200, 268, 310, 367, 402, 626, 648)] + [Fr(1, 2), Fr(1)]
    PHI = [5 / 8] * 5 + [1 / 2, 3 / 8, 3 / 8, 0.0]
    PSI = {(0, 0): 1 / 16, (0, 1): .25, (0, 2): .25, (0, 3): .25, (0, 4): .25, (0, 5): .125, (1, 1): .25, (1, 2): .25,
           (1, 3): .25, (1, 4): .25, (1, 5): .125, (2, 2): .25, (2, 3): .25, (2, 4): .25, (2, 5): .125, (3, 3): .25, (3, 4): .25}
    OUT["Wstar"] = {}
    for prob, th, csw in (("A", "0.969", None), ("A", "0.9685", None), ("B", "0.939", 0), ("B", "0.939", None),
                          ("B", "0.941", None)):
        m = Model(prob, th, EW, c_sw=csw)
        phi = np.array(PHI)
        psi = np.array([PSI.get(pr, 0.0) for pr in m.pairs])
        val = m.value_fixed(phi, psi)
        worst = m.forbidden_max(phi, psi)
        s = m.solve_exact_constraints(method="dual")
        ok = worst is None or worst <= 0
        say("  problem %s, theta = %s%s: Lambda(W*) = %+.5f ; optimum of the programme on the same bands %+.5f ; forbidden patterns %d, largest W* on them %s : %s"
            % (prob, th, " (Hypothesis M)" if csw == 0 else "", val, s["C"], len(m.forb),
               "-" if worst is None else fs(worst), "admissible" if ok else "NOT admissible"))
        OUT["Wstar"]["%s_%.4f%s" % (prob, float(Q(th)), "_hypM" if csw == 0 else "")] = {
            "value": val, "lp_same_bands": s["C"], "admissible": bool(ok), "forbidden_patterns": len(m.forb),
            "max_forbidden_Wstar": None if worst is None else fs(worst)}

    say("")
    say("=" * 100)
    say("4. The grids of the version of 28 December 2026 (commit 6dda5be), without and with the constraints")
    say("=" * 100)
    say("  'priced': the programme of that version (price 1e5 on the patterns of numerical mass > 1e-13 whose largest band")
    say("            starts below c_sw - 1e-9).  'Definition 1': the same grid with one row W_P <= 0 for every forbidden pattern.")
    say("  'violated': forbidden patterns on which the priced solution has W_P > 0 (exact), and the largest such W_P.")
    OUT["v1_grids"] = []

    def v1_row(prob, th, ratios, coarse):
        theta = Q(repr(th))
        lam, K, csw = params(prob, theta)
        best = None
        for r in ratios:
            a0 = float(lam) / r
            ed = make_edges_v1(a0, float(csw), coarse)
            m = Model(prob, theta, ed, a0=a0)
            v, phi, psi = m.solve(v1=True)
            if best is None or v > best[0]:
                best = (v, r, m, phi, psi)
        v, r, m, phi, psi = best
        nbad, worst = 0, None
        if m.forb:
            ph = [Fr(float(x)) for x in phi[:m.L]]
            ps = [((i, j), Fr(float(x))) for (i, j), x in zip(m.pairs, psi) if j < m.L and x != 0.0]
            for cn in m.forb:
                w = Fr(1) - sum(cn[i] * ph[i] for i in range(m.L))
                for (i, j), x in ps:
                    w += (comb(cn[i], 2) if i == j else cn[i] * cn[j]) * x
                if w > 0:
                    nbad += 1
                if worst is None or w > worst:
                    worst = w
        s = m.solve_exact_constraints()
        say("  problem %s  theta = %.4f  alpha0 = level/%.1f  edge at c_sw exactly: %-3s  priced %+.5f  forbidden %4d  violated %4d (largest W %s)  Definition 1 %+.5f"
            % (prob, th, r, "yes" if m.csw_x in m.E else "no", v, len(m.forb), nbad,
               "    -" if worst is None else "%6.3f" % float(worst), s["C"]))
        OUT["v1_grids"].append({"problem": prob, "theta": th, "ratio": r, "edges": m.edges,
                                "edge_at_c_sw": bool(m.csw_x in m.E), "C_priced": v, "forbidden_patterns": len(m.forb),
                                "violated_by_priced_solution": nbad,
                                "max_forbidden_W_priced": None if worst is None else float(worst),
                                "C_definition_1": s["C"]})

    say("Problem A, bands of width 0.02, alpha0 = level/6.5")
    for th in (0.972, 0.970, 0.969, 0.9685, 0.968, 0.965, 0.962, 0.960):
        v1_row("A", th, (6.5,), 0.02)
    say("Problem B, Wu's theorem only, bands of width 0.03, alpha0 = level/6.2 or level/6.7")
    for th in (0.960, 0.955, 0.950, 0.945, 0.941, 0.938, 0.935, 0.932, 0.930):
        v1_row("B", th, (6.2, 6.7), 0.03)

    say("")
    say("total time %.1fs" % (time.time() - T0))
    OUT["seconds"] = time.time() - T0
    with open(os.path.join(HERE, "chen_short_small_lp.json"), "w", encoding="utf-8") as fh:
        json.dump(OUT, fh, indent=1)
    with open(os.path.join(HERE, "chen_short_small_lp.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
