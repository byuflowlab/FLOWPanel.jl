import csv, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "legend.fontsize": 7.5})
lbl = {"CL": r"Lift coeff. $C_L$", "CD": r"Drag coeff. $C_D$", "Cm": r"Pitching moment $C_m$"}
titles = {"weber": "Weber 45° swept wing", "a50k27": "NACA RM A50K27 flying wing"}
sty = {("analysis", "true"): dict(color="darkorange", ls="-", lw=2.6, alpha=0.55),
       ("analysis", "false"): dict(color="saddlebrown", ls="--", lw=1.1, alpha=1.0),
       ("optimization", "true"): dict(color="steelblue", ls="-", lw=0.9, alpha=1.0, marker=".", ms=2.5),
       ("optimization", "false"): dict(color="tab:purple", ls=":", lw=1.2, alpha=1.0)}
def load(w, s, u):
    r = list(csv.DictReader(open(f"data/uf_{w}_{s}_{u}.csv")))
    d = {k: np.array([float(x[k]) for x in r]) for k in ("AOA", "CL", "CD", "Cm")}
    o = np.argsort(d["AOA"]); return {k: v[o] for k, v in d.items()}
def rough(d, k, amin=25):
    out = 0.0
    for sgn in (1, -1):
        m = sgn*d["AOA"] >= amin
        v = d[k][m]
        if len(v) > 2: out = max(out, np.abs(np.diff(v, 2)).max())
    return out
fig, axs = plt.subplots(2, 3, figsize=(11, 6.4))
print("wing    solver        Uind  n    rough CL  rough CD  rough Cm")
for row, w in enumerate(("weber", "a50k27")):
    D = {(s, u): load(w, s, u) for s in ("analysis", "optimization") for u in ("true", "false")}
    for (s, u), d in D.items():
        print(f"{w:7} {s:13} {u:5} {len(d['AOA']):3}  {rough(d,'CL'):8.4f}  {rough(d,'CD'):8.4f}  {rough(d,'Cm'):8.4f}")
        for j, k in enumerate(("CL", "CD", "Cm")):
            axs[row, j].plot(d["AOA"], d[k], label=f"{s}_solver, use_Uind_for_force={u}", **sty[(s, u)])
    for s in ("analysis", "optimization"):
        a, b = D[(s, "true")], D[(s, "false")]
        com = sorted(set(a["AOA"]) & set(b["AOA"]))
        ia = [list(a["AOA"]).index(x) for x in com]; ib = [list(b["AOA"]).index(x) for x in com]
        c = np.array(com); att = np.abs(c) <= 10
        for k in ("CL", "CD", "Cm"):
            dd = a[k][ia] - b[k][ib]
            print(f"   {w} {s}: true-false {k}: |aoa|<=10 max {np.abs(dd[att]).max():.2e} (at 4.2: {dd[c==4.2][0] if (c==4.2).any() else float('nan'):+.2e})  all max {np.abs(dd).max():.2e}")
    for j, k in enumerate(("CL", "CD", "Cm")):
        ax = axs[row, j]; ax.set_xlabel(r"Angle of attack $\alpha$ (deg)"); ax.set_ylabel(lbl[k]); ax.set_xlim(-52, 52)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    axs[row, 1].set_title(titles[w], fontsize=10)
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=4, frameon=False)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig("ll-solvers-comparison.png", dpi=200)
print("ok")
