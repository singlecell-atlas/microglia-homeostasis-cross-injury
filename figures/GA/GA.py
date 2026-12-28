#!/usr/bin/env python3
"""Graphical abstract (optional GigaScience file). Deterministic; no generative image tool.
Left: schematic of the within-stratum comparison (shapes and text only; labelled 'Schematic, not data').
Right: within-stratum H-score shifts (control-cell SD) read from stage-6 result tables:
  pooled ischemia (k = 5) and TBI (k = 4) DerSimonian-Laird estimates with Hartung-Knapp 95% CI and 95% prediction interval
  (results/discovery_s6/s6_D1_heterogeneity.tsv, quantity 'within', method 'DL');
  the two single-nucleus laboratories (results/discovery_s6/s6_D2_assay_boundary.tsv).
Marker fill follows a fixed rule: filled if the 95% CI excludes 0, open otherwise. Plan: review/GRAPHICAL_ABSTRACT_PLAN.md (v2)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fcommon import *  # noqa: F401,F403
from matplotlib.patches import Rectangle, FancyArrowPatch

start()
S6 = RES / "discovery_s6"
H = pd.read_csv(S6 / "s6_D1_heterogeneity.tsv", sep="\t")
H = H[(H.quantity == "within") & (H.method == "DL")].set_index("set")
D2 = pd.read_csv(S6 / "s6_D2_assay_boundary.tsv", sep="\t").set_index("lab")


def pick(setname):
    r = H.loc[setname]
    return dict(est=r["mean"], lo=r["lo"], hi=r["hi"], pi_lo=r["pi_lo"], pi_hi=r["pi_hi"], k=int(r["k"]))


isc, tbi = pick("Ischaemia_k5"), pick("TBI_k4")
rows = [
    dict(row="Ischemia, 5 laboratories (pooled)", cat="Ischaemia", marker="D", **isc),
    dict(row="TBI, 4 laboratories (pooled)", cat="TBI", marker="D", **tbi),
    dict(row="Single-nucleus, TBI (Ji)", cat="TBI", marker="^", est=D2.loc["Ji_Petretto", "within_est"],
         lo=D2.loc["Ji_Petretto", "within_lo"], hi=D2.loc["Ji_Petretto", "within_hi"], pi_lo=np.nan, pi_hi=np.nan, k=1),
    dict(row="Single-nucleus, ischemia (Dong)", cat="Ischaemia", marker="^", est=D2.loc["Dong", "within_est"],
         lo=D2.loc["Dong", "within_lo"], hi=D2.loc["Dong", "within_hi"], pi_lo=np.nan, pi_hi=np.nan, k=1),
]
T = pd.DataFrame(rows)
T["ci_excludes_0"] = (T.hi < 0) | (T.lo > 0)
T["status"] = np.where(T.ci_excludes_0, "observed", "inconclusive")

fig = plt.figure(figsize=(W2, 95 * MM))
GREY = "#555555"

# ---- left: schematic (no data) ----
ax = fig.add_axes([0.01, 0.02, 0.40, 0.96]); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")
ax.text(0.2, 9.6, "Comparing like with like", fontsize=9, weight="bold", va="top")
ax.text(0.2, 8.75, "Schematic, not data", fontsize=7, color=GREY, va="top")
x0, w = 0.6, 1.45
shades = ["#F2F2F2", "#E3E3E3", "#D0D0D0", "#BABABA", "#A2A2A2", "#878787"]
for i in range(6):
    ax.add_patch(Rectangle((x0 + i * w, 5.6), w, 1.1, facecolor=shades[i], edgecolor="#333333", lw=0.5))
ax.text(x0, 7.05, "Reactivity strata (control-cell percentiles)", fontsize=7, va="bottom")
ax.annotate("", xy=(x0 + 6 * w + 0.15, 5.35), xytext=(x0, 5.35), arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"))
ax.text(x0 + 6 * w + 0.2, 5.35, "more\nreactive", fontsize=7, va="center")
sx = x0 + 3 * w  # one stratum
for dx, fc, lab in [(0.45, "white", "control"), (1.0, "#333333", "injured")]:
    ax.add_patch(plt.Circle((sx + dx, 4.25), 0.22, facecolor=fc, edgecolor="#333333", lw=0.6))
ax.text(sx + 0.45, 3.75, "control", fontsize=7, ha="right", va="top")
ax.text(sx + 1.0, 3.75, "injured", fontsize=7, ha="left", va="top")
ax.add_patch(FancyArrowPatch((sx + 0.72, 5.55), (sx + 0.72, 4.55), arrowstyle="-", lw=0.5, color="#333333", linestyle=(0, (2, 1.5))))
ax.text(0.2, 2.6, "Homeostatic transcript scores are compared\nbetween injured and control cells within the\nsame stratum, with animals as units.",
        fontsize=7, va="top")

# ---- right: data ----
ax = fig.add_axes([0.62, 0.36, 0.27, 0.50])
y = np.arange(len(T))[::-1]
for yi, r in zip(y, T.itertuples()):
    col = c(r.cat)
    if np.isfinite(r.pi_lo):
        ax.plot([r.pi_lo, r.pi_hi], [yi, yi], color=col, lw=0.6, solid_capstyle="butt")
    ax.plot([r.lo, r.hi], [yi, yi], color=col, lw=1.6, solid_capstyle="butt")
    ax.plot(r.est, yi, marker=r.marker, ms=6, color=col, mfc=col if r.ci_excludes_0 else "white", mew=1.0, ls="none")
    ax.text(3.25, yi, r.status, fontsize=7, va="center", ha="left", color="#1A1A1A")
zero(ax)
ax.set_yticks(y); ax.set_yticklabels(T.row, fontsize=7)
ax.set_xlim(-5, 3); ax.set_xticks([-4, -2, 0, 2]); ax.tick_params(labelsize=7)
ax.set_xlabel("Within-stratum homeostatic shift\n(control-cell SD; 95% CI)", fontsize=7)
ax.set_title("What the public mouse data show", fontsize=9, weight="bold", loc="left", x=-1.25)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
fig.text(0.45, 0.02, "Thin line, prediction interval for a new laboratory;\n"
         "filled marker, 95% CI excludes 0; open marker, CI includes 0.\n"
         "Relative expression only: a decrease in captured\n"
         "homeostatic UMIs per cell was not detected.\n"
         "Transcripts only: homeostatic protein, identity and function\n"
         "are not assessed by these estimates.", fontsize=7, va="bottom", ha="left", linespacing=1.25)
save(fig, "GA", data={"estimates": T})
