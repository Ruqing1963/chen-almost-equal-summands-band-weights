# -*- coding: utf-8 -*-
"""
chen_short_small_lp.py  --  Paper 13, single-thread numerical part (floating point, NOT a certificate).

Problem A (almost equal summands):  N = p + P_2,  |p - N/2| <= N^theta.
Problem B (small primes):           N = p + P_2,  p <= N^theta.

Band weight on the N^alpha0-rough integers n = N - p (n_i = number of prime factors in band i):
        W(n) = 1 - sum_i phi_i n_i + sum_{i<=j} psi_ij (pairs),
        #{p : N - p = P_2}  >=  sum W(n) - sum_{Omega(n)>=3} [W(n)]_+ .
Units: H = C_N * #{p admissible} / log N.  With sieve level N^lam (root and marks) and switched
price K the functional is

   Lambda = 4 A_-(lam/a0)/lam - sum phi_i U_i + sum psi_ij P_ij - K sum_{|P|>=3} mu_P [W_P]_+ ,
   U_i  = int_band 4 A_+(max((lam-t)/a0,1))/(lam-t) dt/t ,
   P_ij = int int 4 A_-((lam-u-v)/a0)/(lam-u-v) du dv/(uv) ,

and W_P <= 0 is imposed on every pattern whose largest band starts below c_sw (no switching there).

   Problem A:  lam = theta - 1/2,  K = 4/(theta - 1/2),          c_sw = (5 - 5 theta)/2
   Problem B:  lam = theta/2,      K = 4 theta/(theta - 1/2),    c_sw = (5 - 5 theta)/2
(short-interval Bombieri--Vinogradov / Pan--Ding theorem of Wu: level theta - 1/2, coefficient
 variable up to N^beta, beta < (5 theta - 3)/2.)

Single thread.  Run time about two minutes.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time
from math import comb, factorial
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []
BIG = 1.0e5


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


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
UW = np.zeros(_n)
UW[: 2 * _k + 1] = 1.0
WB = np.zeros(_n)
WB[_k: 2 * _k + 1] = 1.0 / SG[_k: 2 * _k + 1]
for i in range(2 * _k + 1, _n):
    UW[i] = UW[i - 1] + 0.5 * DS * (WB[i - 1 - _k] + WB[i - _k])
    WB[i] = UW[i] / SG[i]


def Aplus(s):
    return np.interp(np.clip(s, 1.0, SMAX), SG, AP)


def Aminus(s):
    return np.interp(np.clip(s, 0.0, SMAX), SG, AM)


def wbuch(u):
    return np.interp(np.clip(u, 1.0, SMAX), SG, WB)


# ---------------------------------------------------------------- problems
def params(problem, theta):
    """(lam, K, c_sw): sieve level, switched price, least admissible size of the switched prime."""
    c_sw = (5.0 - 5.0 * theta) / 2.0
    if problem == "A":
        return theta - 0.5, 4.0 / (theta - 0.5), c_sw
    if problem == "B":
        return theta / 2.0, 4.0 * theta / (theta - 0.5), c_sw
    if problem == "C":                      # classical Chen, level 1/2 (check against Paper 12)
        return 0.5, 8.0, 0.0
    raise ValueError(problem)


# ---------------------------------------------------------------- bands and pattern masses
NG = 2000
H = 1.0 / NG


def make_edges(alpha0, c_sw, coarse, top=0.36):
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


def cell_masses(lo, hi):
    j0 = int(math.floor(lo / H + 1e-12))
    j1 = int(math.ceil(hi / H - 1e-12))
    a = np.maximum(np.arange(j0, j1) * H, lo)
    b = np.minimum(np.arange(j0 + 1, j1 + 1) * H, hi)
    return j0, np.log(b / a)


def enumerate_patterns(edges):
    """band multisets of rank >= 3 meeting sum t = 1, with mass int delta(1-sum t) prod dt/t / prod n_i!"""
    B = len(edges) - 1
    ker = [cell_masses(edges[i], edges[i + 1]) for i in range(B)]
    lo, hi = edges[:-1], edges[1:]
    pats, rank2 = [], {}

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
                if m > 1e-13:
                    mult = 1
                    for c in counts:
                        mult *= factorial(c)
                    if k + 1 == 2:
                        rank2[tuple(counts)] = m / mult
                    else:
                        pats.append((tuple(counts), m / mult))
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
    return pats, rank2


def gl_nodes(a, b, n=24):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


class Model:
    def __init__(self, problem, theta, alpha0, coarse=0.03, edges=None, csw=None):
        self.problem, self.theta, self.a0 = problem, theta, alpha0
        self.lam, self.K, self.csw = params(problem, theta)
        if csw is not None:                      # csw = 0: every pattern may be switched (Hypothesis M)
            self.csw = csw
        self.edges = edges if edges is not None else make_edges(alpha0, self.csw, coarse)
        e = self.edges
        self.B = len(e) - 1
        self.M = self.B - 1                      # the band [1/2,1) is never marked
        self.root = 4.0 * float(Aminus(self.lam / alpha0)) / self.lam
        self.U = np.full(self.M, BIG)
        for i in range(self.M):
            if e[i + 1] <= self.lam - 0.02:
                t, w = gl_nodes(e[i], e[i + 1], 48)
                L = self.lam - t
                self.U[i] = float(np.sum(w * 4.0 * Aplus(L / alpha0) / L / t))
        self.pairs, self.P = [], []
        for i in range(self.M):
            for j in range(i, self.M):
                if e[i + 1] + e[j + 1] <= 0.5 + 1e-12:
                    v = self.pair_lower(i, j)
                    if v > 1e-7:
                        self.pairs.append((i, j))
                        self.P.append(v)
        self.P = np.array(self.P)
        self.pats, self.rank2 = enumerate_patterns(e)
        top = [max(i for i, c in enumerate(cn) if c) for cn, _ in self.pats]
        self.adm = np.array([e[i] >= self.csw - 1e-9 for i in top])
        self.mass = np.array([m for _, m in self.pats])
        self.price = np.where(self.adm, self.K * self.mass, BIG)
        self._build_rows()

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

    def _build_rows(self):
        M = self.M
        pidx = {pr: q for q, pr in enumerate(self.pairs)}
        rows, cols, vals = [], [], []
        for r, (cn, _) in enumerate(self.pats):
            nz = [i for i in range(M) if cn[i]]
            for i in nz:
                rows.append(r); cols.append(i); vals.append(-float(cn[i]))
            for a, i in enumerate(nz):
                if (i, i) in pidx and cn[i] >= 2:
                    rows.append(r); cols.append(M + pidx[(i, i)]); vals.append(float(comb(cn[i], 2)))
                for j in nz[a + 1:]:
                    if (i, j) in pidx:
                        rows.append(r); cols.append(M + pidx[(i, j)]); vals.append(float(cn[i] * cn[j]))
        self._rcv = (np.array(rows), np.array(cols), np.array(vals))
        self.nvar0 = M + len(self.pairs)

    def pattern_weights(self, phi, psi):
        r, c, v = self._rcv
        A = csr_matrix((v, (r, c)), shape=(len(self.pats), self.nvar0))
        return 1.0 + A @ np.concatenate([phi, psi])

    def value_fixed(self, phi, psi):
        Wp = self.pattern_weights(phi, psi)
        bad = float(np.max(np.where(self.adm, -1.0, Wp))) if (~self.adm).any() else -1.0
        val = (self.root - float(phi @ np.where(phi > 0, self.U, 0.0)) + float(psi @ self.P)
               - self.K * float(self.mass[self.adm] @ np.maximum(Wp[self.adm], 0)))
        return val, bad                         # bad > 0: an inadmissible pattern has positive weight

    def solve(self, pairs_on=True):
        M, npair, R = self.M, len(self.pairs), len(self.pats)
        c = np.concatenate([self.U, -self.P, self.price])
        r, cc, v = self._rcv
        A = csr_matrix((np.concatenate([v, -np.ones(R)]),
                        (np.concatenate([r, np.arange(R)]), np.concatenate([cc, M + npair + np.arange(R)]))),
                       shape=(R, M + npair + R))
        bounds = ([(0, 4 if u < BIG else 0) for u in self.U] + [(0, 4 if pairs_on else 0)] * npair
                  + [(0, None)] * R)
        res = linprog(c, A_ub=A, b_ub=-np.ones(R), bounds=bounds, method="highs-ds")
        if res.status != 0:
            raise RuntimeError(res.message)
        return self.root - res.fun, res.x[:M], res.x[M:M + npair]


def describe(m, phi, psi):
    Wp = m.pattern_weights(phi, psi)
    sw = m.K * float(m.mass[m.adm] @ np.maximum(Wp[m.adm], 0))
    say("    balance: root %.4f - marks %.4f + pairs %.4f - switched %.4f ; patterns %d (inadmissible %d), max W %.3f"
        % (m.root, float(phi @ np.where(phi > 0, m.U, 0.0)), float(psi @ m.P) if len(psi) else 0.0, sw,
           len(m.pats), int((~m.adm).sum()), float(Wp[m.adm].max())))
    say("    phi: " + "  ".join("[%.4f,%.4f) %.3f" % (m.edges[i], m.edges[i + 1], phi[i])
                                for i in range(m.M) if phi[i] > 1e-9))
    say("    psi: " + ", ".join("(%d,%d) %.3f" % (i, j, x) for (i, j), x in zip(m.pairs, psi) if x > 1e-9))


def best_alpha0(problem, theta, ratios, coarse, csw=None):
    lam = params(problem, theta)[0]
    out = None
    for r in ratios:
        m = Model(problem, theta, lam / r, coarse, csw=csw)
        v, phi, psi = m.solve()
        if out is None or v > out[0]:
            out = (v, r, m, phi, psi)
    return out


if __name__ == "__main__":
    OUT = {"note": "floating point; not a certificate", "A": {}, "B": {}}
    say("=" * 92)
    say("1. Calibration")
    say("=" * 92)
    m = Model("C", 1.0, 1 / 13.27, 0.03)
    v, phi, psi = m.solve()
    say("  classical Chen, level 1/2, alpha0 = 1/13.27: LP constant %.4f   (Paper 12, other bands: 0.9385)" % v)
    OUT["check_paper12"] = v

    def three_term(prob, th, ratios=(4.6, 5.0, 5.4, 5.8)):
        lam = params(prob, th)[0]
        bestv = None
        for r in ratios:
            a0 = lam / r
            ed = sorted(set([round(a0, 10), round(1 / 3, 10), 0.5, 1.0]
                            + [round(a0 + 0.03 * k, 10) for k in range(1, 12) if a0 + 0.03 * k < 0.31]))
            mm = Model(prob, th, a0, edges=ed, csw=0.0)
            ph = np.array([0.5 if ed[i + 1] <= 1 / 3 + 1e-9 else 0.0 for i in range(mm.M)])
            val = mm.value_fixed(ph, np.zeros(len(mm.pairs)))[0]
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
    say("=" * 92)
    say("2. Linear programme (single + pair marks)")
    say("=" * 92)

    def scan(prob, thetas, ratios, coarse, csw, tag):
        rows = []
        for th in thetas:
            t0 = time.time()
            v, r, m, phi, psi = best_alpha0(prob, th, ratios, coarse, csw)
            say("  theta = %.4f  level %.4f  K = %.4f  c_sw = %.4f  alpha0 = %.5f  bands %2d  patterns %6d  C = %+.5f  (%.0fs)"
                % (th, m.lam, m.K, m.csw, m.a0, m.M, len(m.pats), v, time.time() - t0))
            rows.append({"theta": th, "level": m.lam, "K": m.K, "c_sw": m.csw, "alpha0": m.a0, "bands": m.M,
                         "patterns": len(m.pats), "C": v, "edges": m.edges, "phi": phi.tolist(),
                         "psi": {"%d,%d" % pr: float(x) for pr, x in zip(m.pairs, psi) if x > 1e-9}})
            rows[-1]["_obj"] = (m, phi, psi)
        pos = [r for r in rows if r["C"] > 0]
        if pos:
            b = min(pos, key=lambda r: r["theta"])
            say("  smallest theta of this scan with C > 0: %.4f" % b["theta"])
            describe(*b["_obj"])
        else:
            say("  no theta of this scan has C > 0")
        for r in rows:
            del r["_obj"]
        OUT[prob][tag] = rows

    say("Problem A, switching by Wu's theorem (largest prime factor above N^c_sw), bands of width 0.02")
    scan("A", [0.972, 0.970, 0.969, 0.9685, 0.968, 0.965, 0.962, 0.960], (6.5,), 0.02, None, "scan")
    say("Problem B, switching by Wu's theorem only, bands of width 0.03")
    scan("B", [0.960, 0.955, 0.950, 0.945, 0.941, 0.938, 0.935, 0.932, 0.930], (6.2, 6.7), 0.03, None, "scan_wu")
    say("Problem B under Hypothesis M (every pattern switched), bands of width 0.02")
    scan("B", [0.941, 0.940, 0.939, 0.938, 0.935, 0.932, 0.930], (6.5,), 0.02, 0.0, "scan_hypM")

    say("")
    say("=" * 92)
    say("3. The explicit weight W* of the paper (floating point value; the enclosure is in the other script)")
    say("=" * 92)
    E = [144, 156, 200, 268, 310, 367, 402, 626, 648]
    ed = [x / 2000 for x in E] + [0.5, 1.0]
    PHI = [5 / 8] * 5 + [1 / 2, 3 / 8, 3 / 8, 0.0]
    PSI = {(0, 0): 1 / 16, (0, 1): .25, (0, 2): .25, (0, 3): .25, (0, 4): .25, (0, 5): .125, (1, 1): .25, (1, 2): .25,
           (1, 3): .25, (1, 4): .25, (1, 5): .125, (2, 2): .25, (2, 3): .25, (2, 4): .25, (2, 5): .125, (3, 3): .25, (3, 4): .25}
    OUT["Wstar"] = {}
    for prob, th, csw in (("A", 0.969, None), ("A", 0.9685, None), ("B", 0.939, 0.0), ("B", 0.941, None)):
        m = Model(prob, th, ed[0], edges=ed, csw=csw)
        psi = np.array([PSI.get(pr, 0.0) for pr in m.pairs])
        val, bad = m.value_fixed(np.array(PHI), psi)
        lp = m.solve()[0]
        say("  problem %s, theta = %.4f%s: Lambda(W*) = %+.5f ; LP optimum on the same bands %+.5f ; %s"
            % (prob, th, " (Hypothesis M)" if csw == 0.0 else "", val, lp,
               "admissible" if bad <= 0 else "NOT admissible: an unswitchable pattern has W* = %.3f > 0" % bad))
        OUT["Wstar"]["%s_%.4f%s" % (prob, th, "_hypM" if csw == 0.0 else "")] = {"value": val, "lp_same_bands": lp, "admissible": bool(bad <= 0)}
    say("")
    say("total time %.1fs" % (time.time() - T0))
    OUT["seconds"] = time.time() - T0
    with open(os.path.join(HERE, "chen_short_small_lp.json"), "w", encoding="utf-8") as fh:
        json.dump(OUT, fh, indent=1)
    with open(os.path.join(HERE, "chen_short_small_lp.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
