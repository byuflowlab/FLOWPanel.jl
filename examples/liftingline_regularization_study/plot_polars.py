"""Full polars, linear through deep stall, for the regularization candidates."""
import csv, os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
                     "legend.fontsize": 6.5, "axes.titlesize": 8.5})

# (label, scheme, color, linestyle, linewidth)
S = [("no regularization", "none", "darkorange", "-", 1.6),
     (r"current $\Gamma$ filter (paper)", "uniform", "steelblue", "-", 1.1),
     (r"cored kernel $\varepsilon=0.25c$", "core0.25", "firebrick", ":", 1.3),
     ("core + 12 Glauert modes (baseline)", "corr0.25-g12", "k", "-", 1.1),
     (r"baseline + tip blend $0.90\to0.97$", "corr0.25-bl90-97", "tab:green", "--", 1.1)]


def load(wing, key):
    for d in ("out",):
        f = f"{d}/sweep-{wing}-{key}-n40.csv"
        if os.path.exists(f):
            r = list(csv.DictReader(open(f)))
            ok = np.array([x["ok"] == "true" for x in r])
            g = lambda k: np.array([float(x[k]) for x in r])[ok]
            return g("aoa"), g("CL"), g("CD"), g("Cm")
    raise FileNotFoundError(f"{wing} {key}")


# Experimental data (Weber & Brebner Table 4B; NACA RM A50K27)
EXP = {
    "weber": dict(aCL=[2.1, 4.2, 6.3, 8.4, 10.5], CL=[0.121, 0.238, 0.350, 0.456, 0.559],
                  aCD=[4.2, 6.3, 8.4, 10.5], CD=[0.005, 0.012, 0.022, 0.035],
                  pCD=[0.005, 0.012, 0.022, 0.035], pCL=[0.238, 0.350, 0.456, 0.559], aCm=None, Cm=None),
    "a50k27": dict(
        aCL=[-5.97426, -4.97462, -3.97515, -2.92982, -1.93035, -0.931063, 0.0685855, 1.06788, 2.06753, 3.06735,
             4.11125, 5.11054, 6.10858, 7.19352, 8.09879, 9.18444, 10.1802, 11.1764, 12.172, 13.1674],
        CL=[-0.101053, -0.0231579, 0.0526316, 0.136842, 0.212632, 0.286316, 0.364211, 0.437895, 0.515789, 0.595789,
            0.663158, 0.736842, 0.795789, 0.814737, 0.844211, 0.871579, 0.903158, 0.941053, 0.970526, 0.997895],
        aCD=[-3.97515, -2.92982, -1.93035, -0.931063, 0.0685855, 1.06788, 2.06753, 3.06735, 4.11125, 5.11054,
             6.10858, 8.09879, 9.18444, 10.1802, 11.1764, 12.172, 13.1674],
        CD=[0.00834592, 0.0083899, 0.00933814, 0.0102853, 0.010778, 0.0135382, 0.0149386, 0.0186075, 0.022723,
            0.0272962, 0.0314071, 0.0386831, 0.0436847, 0.0495952, 0.0573199, 0.0654955, 0.0745777],
        pCD=[0.00834592, 0.0083899, 0.00933814, 0.0102853, 0.010778, 0.0135382, 0.0149386, 0.0186075, 0.022723,
             0.0272962, 0.0314071, 0.0386831, 0.0436847, 0.0495952, 0.0573199, 0.0654955, 0.0745777, 0.0890969,
             0.103164, 0.124479],
        pCL=[0.0512156, 0.133679, 0.211938, 0.288083, 0.362101, 0.438293, 0.51445, 0.594895, 0.662665, 0.738906,
             0.798218, 0.842813, 0.872548, 0.906535, 0.942684, 0.974617, 1.00657, 1.03444, 1.06442, 1.08613],
        aCm=[-6.03774562, -5.01494306, -3.93954365, -2.9277364, -1.89823568, -0.88378519, 1.12056138, 2.07016703,
             3.0706195, 4.04682072, 5.09912094, 6.09522133, 6.80776737, 7.26302621, 7.78516742, 9.16147189,
             10.17521789, 11.27594987, 12.26197843, 13.60765419],
        Cm=[-0.0997, -0.0989, -0.106, -0.109, -0.111, -0.117, -0.127, -0.132, -0.135, -0.142, -0.14, -0.132,
            -0.104, -0.0988, -0.0772, -0.0588, -0.0412, -0.0213, 0.00109, 0.0283]),
}

LIMS = {  # (full range, zoom) limits: aoa, CL, CD, Cm
    "weber": dict(full=((-50, 50), (-0.8, 0.8), (0, 0.8), (-1.5, 1.5)),
                  zoom=((-20, 25), (-0.75, 0.75), (0, 0.15), (-1.2, 1.2))),
    "a50k27": dict(full=((-50, 50), (-1.0, 1.4), (0, 0.6), (-0.5, 0.3)),
                   zoom=((-20, 25), (-0.5, 1.2), (0, 0.15), (-0.3, 0.1))),
}

for wing, title in (("weber", "Weber 45° swept wing"), ("a50k27", "NACA RM A50K27 flying wing")):
    fig, axs = plt.subplots(2, 4, figsize=(12, 6.0))
    e = EXP[wing]
    for row, rng in enumerate(("full", "zoom")):
        (al, cll, cdl, cml) = LIMS[wing][rng]
        ax_cl, ax_cd, ax_pol, ax_cm = axs[row]
        for lbl, key, c, ls, lw in S:
            try:
                a, CL, CD, Cm = load(wing, key)
            except FileNotFoundError:
                continue
            ax_cl.plot(a, CL, ls, color=c, lw=lw, label=lbl)
            ax_cd.plot(a, CD, ls, color=c, lw=lw)
            m = (a >= al[0]) & (a <= al[1])
            ax_pol.plot(CD[m], CL[m], ls, color=c, lw=lw)
            ax_cm.plot(a, Cm, ls, color=c, lw=lw)
        ek = dict(color="k", ms=4, mfc="white", ls="none", marker="o", label="experiment")
        ax_cl.plot(e["aCL"], e["CL"], **ek); ax_cd.plot(e["aCD"], e["CD"], **ek); ax_pol.plot(e["pCD"], e["pCL"], **ek)
        if e["aCm"] is not None:
            ax_cm.plot(e["aCm"], e["Cm"], **ek)
        for ax in (ax_cl, ax_cd, ax_cm):
            ax.set_xlim(*al); ax.set_xlabel(r"Angle of attack $\alpha$ (deg)")
        ax_cl.set_ylim(*cll); ax_cd.set_ylim(*cdl); ax_cm.set_ylim(*cml)
        ax_pol.set_xlim(*cdl); ax_pol.set_ylim(*cll); ax_pol.set_xlabel(r"$C_D$")
        ax_cl.set_ylabel(r"$C_L$"); ax_cd.set_ylabel(r"$C_D$"); ax_pol.set_ylabel(r"$C_L$"); ax_cm.set_ylabel(r"$C_m$")
        tag = "full sweep" if rng == "full" else "linear to stall"
        ax_cl.set_title(f"Lift ({tag})"); ax_cd.set_title(f"Drag ({tag})")
        ax_pol.set_title(f"Drag polar ({tag})"); ax_cm.set_title(f"Pitching moment ({tag})")
        for ax in axs[row]:
            ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    axs[0, 0].legend(frameon=False, loc="upper left")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(f"polars-{wing}.png", dpi=200)
    plt.close(fig)
print("ok")
