"""Wing loading (Weber) and polars (both wings) for the six regularization options."""
import csv, os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
                     "legend.fontsize": 6.5, "axes.titlesize": 8.5})
rd = lambda f: list(csv.DictReader(open(f)))

# (label, key, color, linestyle, linewidth)
S = [("no regularization", "none", "darkorange", "-", 2.2),
     (r"current $\Gamma$ filter (paper)", "uniform", "steelblue", "-", 1.1),
     ("core + 12 Glauert modes", "corr0.25-g12", "k", "-", 1.1),
     (r"smooth tip blend $0.90\to0.97$", "corr0.25-bl90-97", "tab:green", "--", 1.1),
     ("state blend (per element)", "state-b", "tab:red", "--", 1.0),
     (r"neighbourhood blend $\varepsilon_n=0.25c$", "nbr0.25", "tab:purple", ":", 1.3)]
alpha_of = lambda key: 0.55 if key == "none" else 1.0


def span(f, col):
    r = rd(f); y = np.array([float(x["y"]) for x in r]); v = np.array([float(x[col]) for x in r]); m = y >= 0
    return y[m], v[m]


def clean(ax):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)


# ---------------------------- Weber wing loading -------------------------------
y2b = [0.0, 0.041, 0.082, 0.163, 0.245, 0.367, 0.510, 0.653, 0.898, 0.949]
expcl = {4.2: [0.235, 0.241, 0.248, 0.253, 0.251, 0.251, 0.251, 0.246, 0.192, 0.171],
         8.4: [0.466, 0.476, 0.483, 0.494, 0.494, 0.493, 0.493, 0.48, np.nan, 0.34]}
fig, axs = plt.subplots(3, 3, figsize=(11, 8.4))
# Row 1: attached flow
ax = axs[0, 0]
for a in (4.2, 8.4):
    for lbl, key, c, ls, lw in S:
        ax.plot(*span(f"out/loading-{key}-{a}.csv", "cl"), ls, color=c, lw=lw, alpha=alpha_of(key), label=lbl if a == 4.2 else None)
    ax.plot(y2b, expcl[a], "o", color="k", mfc="white", ms=4, label="experiment" if a == 4.2 else None)
ax.set_xlim(0, 1); ax.set_ylim(0, 0.62); ax.set_title(r"Attached: $c_\ell$ at $\alpha=4.2^\circ$ and $8.4^\circ$"); ax.set_ylabel(r"$c_\ell$")
ax.legend(frameon=False, loc="lower left")
for ax, a, top in ((axs[0, 1], 4.2, 0.45), (axs[0, 2], 8.4, 0.8)):
    for lbl, key, c, ls, lw in S:
        ax.plot(*span(f"out/loading-{key}-{a}.csv", "cl"), ls, color=c, lw=lw, alpha=alpha_of(key), marker="." if key != "none" else None, ms=3)
    ax.plot(y2b, expcl[a], "o", color="k", mfc="white", ms=4)
    ax.set_xlim(0.8, 1.0); ax.set_ylim(-0.45, top); ax.set_ylabel(r"$c_\ell$")
    ax.set_title(rf"Attached, $\alpha={a}^\circ$: outboard (dots = elements)")
# Rows 2-3: post stall, effective angle and sectional lift
for j, a in enumerate((16, 30, 40)):
    for lbl, key, c, ls, lw in S:
        axs[1, j].plot(*span(f"out/dist-weber-{key}-{a}.csv", "alpha"), ls, color=c, lw=lw, alpha=alpha_of(key))
        axs[2, j].plot(*span(f"out/dist-weber-{key}-{a}.csv", "cl"), ls, color=c, lw=lw, alpha=alpha_of(key))
    axs[1, j].set_ylim(-20, 80); axs[1, j].set_ylabel(r"$\alpha_\Lambda$ (deg)")
    axs[1, j].set_title(rf"Post stall, $\alpha={a}^\circ$: effective angle")
    axs[2, j].set_ylim(-0.5, 2.0); axs[2, j].set_ylabel(r"$c_\ell$")
    axs[2, j].set_title(rf"Post stall, $\alpha={a}^\circ$: sectional lift (clipped at 2)")
for ax in axs.flat:
    ax.set_xlabel(r"$2y/b$"); clean(ax)
    if ax not in (axs[0, 1], axs[0, 2]): ax.set_xlim(0, 1)
fig.suptitle("Weber wing: spanwise loading (40 elements per semi-span)", fontsize=10)
fig.tight_layout(); fig.savefig("final-loading-weber.png", dpi=200); plt.close(fig)

# ---------------------------------- Polars --------------------------------------
src = open("plot_polars.py").read()
exec(src[src.index("def load(wing, key):"):src.index("for wing, title in")])   # load(), EXP, LIMS
for wing, title in (("weber", "Weber 45° swept wing"), ("a50k27", "NACA RM A50K27 flying wing")):
    fig, axs = plt.subplots(2, 4, figsize=(12, 6.0))
    e = EXP[wing]
    for row, rng in enumerate(("full", "zoom")):
        (al, cll, cdl, cml) = LIMS[wing][rng]
        ax_cl, ax_cd, ax_pol, ax_cm = axs[row]
        for lbl, key, c, ls, lw in S:
            a, CL, CD, Cm = load(wing, key)
            kw = dict(color=c, lw=lw, alpha=alpha_of(key))
            ax_cl.plot(a, CL, ls, label=lbl, **kw); ax_cd.plot(a, CD, ls, **kw); ax_cm.plot(a, Cm, ls, **kw)
            m = (a >= al[0]) & (a <= al[1]); ax_pol.plot(CD[m], CL[m], ls, **kw)
        ek = dict(color="k", ms=3.5, mfc="white", ls="none", marker="o", label="experiment")
        ax_cl.plot(e["aCL"], e["CL"], **ek); ax_cd.plot(e["aCD"], e["CD"], **ek); ax_pol.plot(e["pCD"], e["pCL"], **ek)
        if e["aCm"] is not None: ax_cm.plot(e["aCm"], e["Cm"], **ek)
        for ax in (ax_cl, ax_cd, ax_cm): ax.set_xlim(*al); ax.set_xlabel(r"$\alpha$ (deg)")
        ax_cl.set_ylim(*cll); ax_cd.set_ylim(*cdl); ax_cm.set_ylim(*cml)
        ax_pol.set_xlim(*cdl); ax_pol.set_ylim(*cll); ax_pol.set_xlabel(r"$C_D$")
        ax_cl.set_ylabel(r"$C_L$"); ax_cd.set_ylabel(r"$C_D$"); ax_pol.set_ylabel(r"$C_L$"); ax_cm.set_ylabel(r"$C_m$")
        tag = "full sweep" if rng == "full" else "linear to stall"
        for t, ax in zip(("Lift", "Drag", "Drag polar", "Pitching moment"), axs[row]): ax.set_title(f"{t} ({tag})"); clean(ax)
    axs[0, 0].legend(frameon=False, loc="upper left")
    fig.suptitle(title, fontsize=10); fig.tight_layout(); fig.savefig(f"final-polars-{wing}.png", dpi=200); plt.close(fig)
print("ok")
