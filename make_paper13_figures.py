# -*- coding: utf-8 -*-
"""make_paper13_figures.py -- three vector figures for Paper 13 (reads chen_short_small_lp.json).

Figures 2 and 3 show the output of the floating-point search of chen_short_small_lp.py (version of
30 December 2026: finitely many grids, pattern conditions of Definition 1 imposed exactly).  They are
not used in any proof.  Figure 1 (history of the exponents) does not depend on the search."""
import os, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "chen_short_small_lp.json"), encoding="utf-8"))
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9.5,
                     "axes.spines.top": False, "axes.spines.right": False})
INK, BLUE, RED, GREY = "#1a1a1a", "#1f4e8c", "#a8322d", "#7a7a7a"

# ---------------------------------------------------------------- figure 1: history
HA = [(1978, 0.98, "Ross"), (1993, 0.974, "Wu"), (1993.6, 0.9729, "S.--V."), (1994, 0.973, "Wu"),
      (1999, 0.972, "Cai--Lu"), (2004, 0.971, "Wu"), (2008, 0.97, "Cai")]
HB = [(2002, 0.95, "Cai"), (2011, 0.945, "Li--Cai"), (2015, 0.941, "Cai"), (2025, 0.9409, "R. Li (arXiv)")]
OFF = {("Ross", 0.98): (4, 5), ("Wu", 0.974): (-46, 3), ("S.--V.", 0.9729): (-58, -6), ("Wu", 0.973): (5, 12),
       ("Cai--Lu", 0.972): (3, 5), ("Wu", 0.971): (-42, -11), ("Cai", 0.97): (5, 5), ("Cai", 0.95): (4, 5),
       ("Li--Cai", 0.945): (4, -11), ("Cai", 0.941): (4, 5), ("R. Li (arXiv)", 0.9409): (-30, -12)}
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.1))
for a, H, new, ttl in ((ax[0], HA, (0.969, "Theorem 1.2", "-"), r"almost equal summands: $|p-N/2|\leq N^{\theta}$"),
                       (ax[1], HB, (0.939, "Prop. 1.5 (conditional)", "--"), r"small primes: $p\leq N^{\theta}$")):
    xs = [h[0] for h in H] + [2026.9]
    ys = [min(g[1] for g in H[:k + 1]) for k in range(len(H))] + [min(h[1] for h in H)]
    a.step(xs, ys, where="post", color=INK, lw=1.1)
    a.plot([h[0] for h in H], [h[1] for h in H], "o", ms=3.5, color=INK)
    for k, (yr, th, nm) in enumerate(H):
        a.annotate("%s %g" % (nm.replace("--", "\u2013"), th), (yr, th), textcoords="offset points",
                   xytext=OFF[(nm, th)], fontsize=7.5, color=INK)
    a.axhline(new[0], color=RED, lw=1.0, ls=new[2])
    a.plot([2026.9], [new[0]], "s", ms=4.5, color=RED, mfc="white" if new[2] == "--" else RED)
    a.annotate("%s: %g" % (new[1], new[0]), (xs[0], new[0]), textcoords="offset points", xytext=(2, -11),
               fontsize=8, color=RED)
    a.set_title(ttl, fontsize=9.5)
    a.set_xlabel("year")
    a.set_ylabel(r"exponent $\theta$")
    a.set_xlim(xs[0] - 2, 2029)
    a.set_ylim(new[0] - 0.003, H[0][1] + 0.002)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig1_exponent_history.pdf"))
plt.close(fig)

# ---------------------------------------------------------------- figure 2: values of the search
# One grey dot per grid of the family (alpha0 and band edges), the line joins the largest value at
# each theta.  These are floating-point values on finitely many grids, not bounds for the method.
YLIM = (-0.52, 0.36)


def panel(a, rows, color, ls, label, mfc=None, dots=GREY):
    rows = sorted(rows, key=lambda r: r["theta"])
    for r in rows:
        ys = [g["C"] for g in r["grids"] if YLIM[0] < g["C"] < YLIM[1]]
        a.plot([r["theta"]] * len(ys), ys, ".", ms=3.0, color=dots, alpha=0.55, zorder=1)
    kw = {"mfc": mfc} if mfc else {}
    a.plot([r["theta"] for r in rows], [r["C"] for r in rows], ls, marker="o", ms=3.5, color=color, lw=1.1,
           label=label, zorder=3, **kw)
    return rows


fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
A = panel(ax[0], D["A"]["scan"], BLUE, "-", "largest value over the grids tried")
ax[0].plot([], [], ".", ms=4, color=GREY, label="one grid of the family")
ax[0].axhline(0, color=GREY, lw=0.7)
ax[0].axvline(0.97, color=INK, lw=0.8, ls=":")
ax[0].annotate("Cai 0.97", (0.97, -0.46), fontsize=8, rotation=90, textcoords="offset points", xytext=(3, 0))
ax[0].plot([0.969], [D["Wstar"]["A_0.9690"]["value"]], "s", ms=5, color=RED, zorder=4,
           label=r"$\Lambda_{\rm short}(0.969;W^{*})$, enclosed")
ax[0].set_xlabel(r"$\theta$"); ax[0].set_ylabel("value of the functional (floating point)")
ax[0].set_title("almost equal summands (search)", fontsize=9.5)
ax[0].set_ylim(*YLIM)
ax[0].legend(frameon=False, fontsize=7.2, loc="upper left")
panel(ax[1], D["B"]["scan_wu"], BLUE, "-", "largest value, Wu's theorem only")
panel(ax[1], D["B"]["scan_hypM"], RED, "--", "largest value under Hypothesis M", mfc="white", dots="#c9a09d")
ax[1].axhline(0, color=GREY, lw=0.7)
ax[1].axvline(0.9409, color=INK, lw=0.8, ls=":")
ax[1].annotate("Li 0.9409", (0.9409, -0.46), fontsize=8, rotation=90, textcoords="offset points", xytext=(3, 0))
ax[1].set_xlabel(r"$\theta$"); ax[1].set_title("small primes (search)", fontsize=9.5)
ax[1].set_ylim(*YLIM)
ax[1].legend(frameon=False, fontsize=7.2, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig2_constant_curves.pdf"))
plt.close(fig)

# ---------------------------------------------------------------- figure 3: weights
fig, ax = plt.subplots(1, 1, figsize=(6.2, 3.0))
r = [x for x in A if abs(x["theta"] - 0.969) < 1e-9][0]
e, phi = r["edges"], r["phi"]
xs, ys = [], []
for i, p in enumerate(phi):
    xs += [e[i], e[i + 1]]; ys += [p, p]
g = r["best_grid"]
glabel = (r"\lambda/%s" % g[4:]) if g.startswith("lam/") else (r"\tau" if g == "tau" else g)
ax.plot(xs, ys, color=BLUE, lw=1.1,
        label=r"$\varphi_i$ found by the search at $\theta=0.969$ (grid $\alpha_0=%s$, %d bands)" % (glabel, r["bands"]))
E = [144, 156, 200, 268, 310, 367, 402, 626, 648, 1000]
P = [5 / 8] * 5 + [1 / 2, 3 / 8, 3 / 8, 0]
xs, ys = [], []
for i, p in enumerate(P):
    xs += [E[i] / 2000, E[i + 1] / 2000]; ys += [p, p]
ax.plot(xs, ys, color=RED, lw=1.3, ls="--", label=r"explicit weight $W^{*}$ (eight marked bands)")
ax.axvline(0.469, color=GREY, lw=0.7, ls=":")
ax.annotate(r"level $\theta-\frac{1}{2}$", (0.469, 0.55), fontsize=8, textcoords="offset points", xytext=(-52, 0))
ax.set_xlabel(r"$t=\log p/\log N$"); ax.set_ylabel(r"$\varphi$")
ax.set_xlim(0.06, 0.5); ax.set_ylim(-0.02, 0.75)
ax.legend(frameon=False, fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig3_band_weights.pdf"))
plt.close(fig)
print("figures written")
