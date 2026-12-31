#!/usr/bin/env python3
"""Original-vector graphical abstract for the GigaScience candidate.

The brain and microglia icons are schematic artwork drawn by deterministic code,
not microscopy, an empirical anatomical map, or BioRender assets. Statistical
values are read from the verified stage-6 result tables, never typed into art.
The full four-row source table remains available as Data S1.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fcommon import *  # noqa: F401,F403
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Arc

start()
S6 = RES / "discovery_s6"
H = pd.read_csv(S6 / "s6_D1_heterogeneity.tsv", sep="\t")
H = H[(H.quantity == "within") & (H.method == "DL")].set_index("set")
D2 = pd.read_csv(S6 / "s6_D2_assay_boundary.tsv", sep="\t").set_index("lab")


def pick(setname):
    r = H.loc[setname]
    return dict(est=r["mean"], lo=r["lo"], hi=r["hi"],
                pi_lo=r["pi_lo"], pi_hi=r["pi_hi"], k=int(r["k"]))


isc, tbi = pick("Ischaemia_k5"), pick("TBI_k4")
rows = [
    dict(row="Ischemia, 5 laboratories (pooled)", cat="Ischaemia", marker="D", **isc),
    dict(row="TBI, 4 laboratories (pooled)", cat="TBI", marker="D", **tbi),
    dict(row="Single-nucleus, TBI (Ji)", cat="TBI", marker="^",
         est=D2.loc["Ji_Petretto", "within_est"], lo=D2.loc["Ji_Petretto", "within_lo"],
         hi=D2.loc["Ji_Petretto", "within_hi"], pi_lo=np.nan, pi_hi=np.nan, k=1),
    dict(row="Single-nucleus, ischemia (Dong)", cat="Ischaemia", marker="^",
         est=D2.loc["Dong", "within_est"], lo=D2.loc["Dong", "within_lo"],
         hi=D2.loc["Dong", "within_hi"], pi_lo=np.nan, pi_hi=np.nan, k=1),
]
T = pd.DataFrame(rows)
T["ci_excludes_0"] = (T.hi < 0) | (T.lo > 0)
T["status"] = np.where(T.ci_excludes_0, "observed", "inconclusive")

NAVY = "#23364A"
MUTED = "#53677A"
LINE = "#D7E1E9"
BLUE = c("Ischaemia")
RED = c("TBI")


def card(ax, x, y, w, h):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
        boxstyle="round,pad=0,rounding_size=2.5", facecolor="white",
        edgecolor=LINE, linewidth=0.7))


def brain(ax, cx, cy, scale, kind):
    """Simple original outline; the injury marks are illustrative, not lesion maps."""
    sx = lambda x: cx + x * scale
    sy = lambda y: cy + y * scale
    ax.add_patch(Ellipse((cx,cy),2.65*scale,1.9*scale,
                         facecolor="#F1F5F8",edgecolor=NAVY,lw=0.9))
    ax.add_patch(FancyBboxPatch((sx(-0.13),sy(-1.08)),0.26*scale,0.32*scale,
        boxstyle="round,pad=0,rounding_size=0.4",facecolor="#F1F5F8",edgecolor=NAVY,lw=0.7))
    ax.plot([cx,cx],[sy(-0.63),sy(0.87)],color="#8293A0",lw=0.5)
    for dx,ang in ((-0.55,20),(0.55,160)):
        ax.add_patch(Arc((sx(dx),sy(0.20)),1.05*scale,0.82*scale,
                         angle=ang,theta1=20,theta2=155,edgecolor="#9DB0BE",lw=0.5))
    if kind == "TBI":
        ax.plot([sx(0.65),sx(0.27)],[sy(1.38),sy(0.70)],color=RED,lw=1.3,
                solid_capstyle="round")
        ax.plot([sx(0.54),sx(0.80)],[sy(0.93),sy(0.67)],color=RED,lw=0.8)
    else:
        ax.plot([sx(0.42),sx(0.92)],[sy(0.42),sy(0.42)],color=BLUE,lw=1.0)
        ax.add_patch(Circle((sx(0.72),sy(0.42)),0.14*scale,
                            facecolor="white",edgecolor=BLUE,lw=1.0))
        ax.plot([sx(0.63),sx(0.81)],[sy(0.33),sy(0.51)],color=BLUE,lw=0.9)


def microglia(ax, cx, cy, scale):
    """Same stylized morphology for both groups: no implied cell-shape result."""
    directions = [(0,1.0),(0.72,0.76),(1,0.10),(0.78,-0.70),
                  (0,-1.0),(-0.78,-0.70),(-1,0.10),(-0.72,0.76)]
    for dx,dy in directions:
        p0=(cx+0.45*scale*dx,cy+0.45*scale*dy)
        p1=(cx+1.10*scale*dx,cy+1.20*scale*dy)
        p2=(cx+1.65*scale*dx,cy+1.72*scale*dy)
        ax.plot([p0[0],p1[0],p2[0]],[p0[1],p1[1],p2[1]],
                color="#557B98",lw=0.85,solid_capstyle="round")
        side=-1 if dx>=0 else 1
        ax.plot([p1[0],p1[0]+side*0.42*scale],
                [p1[1],p1[1]+0.45*scale],color="#557B98",lw=0.65)
    ax.add_patch(Circle((cx,cy),0.56*scale,facecolor="#D9E9F4",edgecolor="#466A85",lw=0.9))
    ax.add_patch(Circle((cx,cy),0.23*scale,facecolor="#84A7BF",edgecolor="none"))


def fmt(x):
    return f"{x:.2f}".replace("-", "−")


fig = plt.figure(figsize=(W2, 86 * MM),facecolor="white")
ax = fig.add_axes([0,0,1,1]);ax.set_xlim(0,170);ax.set_ylim(0,86);ax.axis("off")
ax.add_patch(FancyBboxPatch((0,0),170,86,boxstyle="square,pad=0",
                            facecolor="#FBFCFD",edgecolor="none"))
ax.text(6,81,"Microglial homeostatic RNA after brain injury",fontsize=10,
        weight="bold",color=NAVY,va="center")
ax.text(6,74.7,"A cross-laboratory comparison within similar reactivity strata",
        fontsize=7,color=MUTED,va="center")

# Injury-model context, with separate TBI and ischemia symbols.
card(ax,5,16,43,54)
ax.text(9,64.5,"PUBLIC MOUSE DATA",fontsize=7,weight="bold",color=NAVY)
ax.plot([9,44],[61.5,61.5],color=LINE,lw=0.6)
brain(ax,18,51,4.6,"TBI")
ax.text(28,52.5,"TBI",fontsize=8,weight="bold",color=RED,va="center")
ax.text(28,47.7,"Traumatic injury",fontsize=7,color=MUTED,va="center")
ax.plot([9,44],[42.4,42.4],color=LINE,lw=0.6)
brain(ax,18,32,4.6,"Ischemia")
ax.text(28,33.2,"Ischemia",fontsize=8,weight="bold",color=BLUE,va="center")
ax.text(28,28.4,"Focal injury",fontsize=7,color=MUTED,va="center")
ax.text(9,20,"Independent laboratories",fontsize=7.0,color=MUTED)

# Conceptual matching; identical microglia icons avoid a morphology claim.
card(ax,51,16,59,54)
ax.text(55,64.5,"COMPARE LIKE WITH LIKE",fontsize=7,weight="bold",color=NAVY)
ax.plot([55,106],[61.5,61.5],color=LINE,lw=0.6)
ax.text(80.5,56.5,"Similar R score",ha="center",fontsize=8,color=NAVY)
shades=["#E7EEF3","#D5E3EC","#BFD5E3","#A8C9DC","#90B9D1","#74A5C4"]
for i,col in enumerate(shades):
    ax.add_patch(FancyBboxPatch((58+i*7.65,49),7.4,3.4,
        boxstyle="round,pad=0,rounding_size=0.55",facecolor=col,edgecolor="white",lw=0.25))
ax.add_patch(FancyBboxPatch((58+3*7.65,48.5),7.4,4.4,
    boxstyle="round,pad=0,rounding_size=0.55",facecolor="none",edgecolor=NAVY,lw=0.9))
microglia(ax,69,35,3.2);microglia(ax,93,35,3.2)
ax.text(81,35,"vs",fontsize=8,color=MUTED,ha="center",va="center")
ax.text(69,23.8,"Control",fontsize=8,color=NAVY,ha="center")
ax.text(93,23.8,"Injured",fontsize=8,color=NAVY,ha="center")
ax.text(80.5,18.4,"Compare relative H score",fontsize=7,color=MUTED,ha="center")

# The numbers and intervals below come directly from the stage-6 tables.
card(ax,113,16,52,54)
ax.text(117,64.5,"POOLED WITHIN STRATA",fontsize=7,weight="bold",color=NAVY)
ax.plot([117,161],[61.5,61.5],color=LINE,lw=0.6)
for yy,name,r,col in ((52,"Ischemia",T.iloc[0],BLUE),(34,"TBI",T.iloc[1],RED)):
    ax.add_patch(FancyBboxPatch((117,yy-10),2.2,14,
        boxstyle="round,pad=0,rounding_size=1",facecolor=col,edgecolor="none"))
    ax.text(121,yy+1.8,name,fontsize=8,weight="bold",color=col,va="center")
    ax.text(161,yy+1.8,fmt(r.est)+" SD",fontsize=9,weight="bold",color=NAVY,
            ha="right",va="center")
    ax.text(121,yy-4.0,f"{r.k} labs · 95% CI {fmt(r.lo)} to {fmt(r.hi)}",
            fontsize=7.0,color=MUTED,va="center")
    ax.text(121,yy-8.5,"Lower relative RNA" if r.ci_excludes_0 else "Inconclusive",
            fontsize=7.0,color=col,va="center")
ax.plot([117,161],[41,41],color=LINE,lw=0.6)

ax.text(6,9.1,"Ischemia: lower relative H score",fontsize=8,weight="bold",color=BLUE)
ax.text(88,9.1,"TBI: inconclusive",fontsize=8,weight="bold",color=RED)
ax.text(6,4.1,"Schematic icons · Relative transcript scores; these estimates do not measure protein or function.",
        fontsize=7.0,color=MUTED)

save(fig,"GA",data={"estimates":T})
