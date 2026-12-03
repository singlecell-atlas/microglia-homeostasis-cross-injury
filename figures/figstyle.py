#!/usr/bin/env python3
"""figstyle — shared publication-figure standard for analysis projects (vendored copy of the author's module, v0.4).

Style PROFILES (v0.4, 2026-11-06): the hub ships one DEFAULT profile (Arial, Okabe-Ito, sizes below). A project may
declare its own `figstyle.toml` (next to manuscript.toml, or FIGSTYLE_PROFILE=<file>); figstyle discovers it from the
script directory / cwd upwards. Colors are mapped to NAMED categories (`figstyle.color("tumour")`), not to plot order,
so their meaning is stable across figures; categorical / sequential / diverging palettes are kept apart.

Import side (plotting scripts):
    import figstyle
    P = figstyle.apply()                   # loads the project profile (or defaults); never substitutes the font silently
    fig, axes = plt.subplots(...)
    figstyle.panel_label(ax, "A")
    ax.plot(x, y, color=figstyle.color("tumour"))
    figstyle.symmetric(ax, x=True, y=True) # only where zero is the meaningful center
    figstyle.save(fig, "figures/Fig1/Fig1")  # exports the profile formats, runs QA, writes Fig1_qa.json

CLI side (QA, no matplotlib needed for package/PDF checks):
    figstyle check figures/Fig1 [...]      # package completeness, exported-PDF fonts vs profile, formats, qa.json review items
    figstyle fonts Fig1.pdf                # fonts referenced by the PDF; fails on a font outside the profile
    figstyle init figures/Fig2             # scaffold a reproducible figure package (never overwrites)
    figstyle profile [--write PATH]        # show the effective profile (or write a commented template to start from)
    figstyle palette [--profile FILE]      # pairwise distinguishability of the categorical colors (CIELAB distance)
    figstyle render Fig1.pdf [--dpi 150]   # rasterize for visual inspection (pdftoppm if present, else the exported PNG)
"""
from __future__ import annotations
import json, math, os, re, shutil, subprocess, sys, zlib
from pathlib import Path

# ---------------------------------------------------------------- default profile (the hub default; projects override)
PALETTE = {"black": "#000000", "orange": "#E69F00", "skyblue": "#56B4E9", "green": "#009E73",
           "yellow": "#F0E442", "blue": "#0072B2", "vermillion": "#D55E00", "purple": "#CC79A7"}
CYCLE = [PALETTE[k] for k in ("blue", "vermillion", "green", "orange", "purple", "skyblue", "yellow", "black")]
GREY = "#7F7F7F"
SIZES = {"base": 7, "label": 8, "tick": 6, "legend": 6, "panel": 10}   # points at final print size

DEFAULT_PROFILE = {
    "name": "hub-default",
    "font": {"family": "Arial", "allowed_sizes": [6, 7, 8, 10], "require_exact_family": True},
    "sizes": dict(SIZES),
    "panel_label": {"case": "upper", "weight": "bold", "dx": -0.08, "dy": 1.08, "expect_sequential": True},
    "lines": {"axes_linewidth": 0.6, "line_linewidth": 1.0, "marker_size": 3.0, "grid_linewidth": 0.4},
    "export": {"formats": ["pdf", "png"], "dpi": 600, "background": "white", "transparent": False},
    "colors": {"cycle": list(CYCLE), "categorical": {}, "sequential": "viridis", "diverging": "RdBu_r",
               "strict_categorical": False, "min_distance": 20.0},
    "table": {"font": "Arial", "size": 8, "borders": "horizontal", "number_format": "0.00"},
    "exceptions": {},      # per figure: {"Fig3": {"font_sizes": [5], "equal_aspect": true, "note": "..."}}
    "_source": "built-in defaults",
}

def _deep_update(base, upd):
    for k, v in upd.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict): _deep_update(base[k], v)
        else: base[k] = v
    return base

def find_profile(start: Path | None = None):
    """FIGSTYLE_PROFILE, else the nearest figstyle.toml walking up from `start` (script dir, then cwd), else manuscript/figstyle.toml."""
    env = os.environ.get("FIGSTYLE_PROFILE")
    if env and Path(env).exists(): return Path(env)
    starts = [start] if start else []
    main = sys.modules.get("__main__"); f = getattr(main, "__file__", None)
    if f: starts.append(Path(f).resolve().parent)
    starts.append(Path.cwd())
    for s in starts:
        for d in [s, *s.parents]:
            for cand in (d / "figstyle.toml", d / "manuscript" / "figstyle.toml"):
                if cand.exists(): return cand
    return None

def load_profile(path: Path | str | None = None):
    import copy, tomllib
    prof = copy.deepcopy(DEFAULT_PROFILE)
    p = Path(path) if path else find_profile()
    if p and p.exists():
        with open(p, "rb") as fh: user = tomllib.load(fh)
        _deep_update(prof, user); prof["_source"] = str(p)
    for k in ("cycle",):
        prof["colors"][k] = [str(c) for c in prof["colors"][k]]
    return prof

_ACTIVE = None
def active():
    global _ACTIVE
    if _ACTIVE is None: _ACTIVE = load_profile()
    return _ACTIVE

class FontUnavailable(RuntimeError): pass

def _font_or_die(family):
    from matplotlib import font_manager as fm
    try: return fm.findfont(family, fallback_to_default=False)
    except Exception as e:
        raise FontUnavailable(f"{family!r} is not visible to matplotlib — the figure standard forbids silent substitution. "
                              "Install the font (e.g. ~/.local/share/fonts/) or change the project profile (figstyle.toml) deliberately; "
                              "never let a fallback font creep into a figure.") from e

def apply(base: int | None = None, profile: str | Path | None = None):
    """Set rcParams from the project profile (or defaults). Raises FontUnavailable rather than substituting."""
    global _ACTIVE
    import matplotlib as mpl
    from cycler import cycler
    P = load_profile(profile); _ACTIVE = P
    fam = P["font"]["family"]; _font_or_die(fam)
    s = dict(P["sizes"]); s["base"] = base or s["base"]; P["sizes"] = s
    serif = fam.lower() in ("times new roman", "times", "georgia", "cambria")
    mpl.rcParams.update({
        "font.family": "serif" if serif else "sans-serif", ("font.serif" if serif else "font.sans-serif"): [fam],
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "font.size": s["base"], "axes.labelsize": s["label"], "axes.titlesize": s["label"],
        "xtick.labelsize": s["tick"], "ytick.labelsize": s["tick"], "legend.fontsize": s["legend"],
        "axes.prop_cycle": cycler(color=P["colors"]["cycle"]),
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": P["lines"]["axes_linewidth"], "lines.linewidth": P["lines"]["line_linewidth"],
        "lines.markersize": P["lines"]["marker_size"], "grid.linewidth": P["lines"]["grid_linewidth"],
        "xtick.major.width": P["lines"]["axes_linewidth"], "ytick.major.width": P["lines"]["axes_linewidth"],
        "figure.constrained_layout.use": True,
        "figure.dpi": 100, "savefig.dpi": P["export"]["dpi"],
        "figure.facecolor": P["export"]["background"], "savefig.facecolor": P["export"]["background"],
        "savefig.transparent": bool(P["export"]["transparent"]),
        "legend.frameon": False,
    })
    return P

def color(name: str):
    """Named category -> hex from the profile's [colors.categorical]; a missing name is an error (meaning must be explicit)."""
    cats = active()["colors"]["categorical"]
    if name in cats: return cats[name]
    if name in PALETTE: return PALETTE[name]
    raise KeyError(f"no categorical color named {name!r} in the profile ({active()['_source']}); define it under [colors.categorical]")

def cmap(kind: str):
    """'sequential' or 'diverging' colormap name from the profile (keeps the palette types apart)."""
    return active()["colors"][kind]

def panel_label(ax, letter, dx=None, dy=None):
    P = active(); pl = P["panel_label"]
    letter = letter.upper() if pl["case"] == "upper" else letter.lower()
    t = ax.text(pl["dx"] if dx is None else dx, pl["dy"] if dy is None else dy, letter, transform=ax.transAxes,
                fontsize=P["sizes"]["panel"], fontweight=pl["weight"], va="bottom", ha="right", clip_on=False)
    t.set_gid(f"panel-label:{letter}")
    return t

def symmetric(ax, x=False, y=False, equal=False):
    if x: m = max(abs(v) for v in ax.get_xlim()); ax.set_xlim(-m, m)
    if y: m = max(abs(v) for v in ax.get_ylim()); ax.set_ylim(-m, m)
    if equal: ax.set_aspect("equal", adjustable="box")

# ---------------------------------------------------------------- color science (stdlib)
def hex_to_rgb(h):
    h = h.lstrip("#"); return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))

def rgb_to_lab(rgb):
    def lin(c): return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
    r, g, b = (lin(c) for c in rgb)
    X = r * 0.4124 + g * 0.3576 + b * 0.1805; Y = r * 0.2126 + g * 0.7152 + b * 0.0722; Z = r * 0.0193 + g * 0.1192 + b * 0.9505
    def f(t): return t ** (1 / 3) if t > 0.008856 else 7.787 * t + 16 / 116
    fx, fy, fz = f(X / 0.95047), f(Y / 1.0), f(Z / 1.08883)
    return (116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz))

def lab_distance(h1, h2):
    a, b = rgb_to_lab(hex_to_rgb(h1)), rgb_to_lab(hex_to_rgb(h2))
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))

def palette_report(P=None):
    """Pairwise CIELAB distances of the named categorical colors (+ cycle); pairs below min_distance are review items."""
    P = P or active(); cats = dict(P["colors"]["categorical"]) or {f"cycle{i}": c for i, c in enumerate(P["colors"]["cycle"])}
    items = list(cats.items()); probs = []
    for i, (n1, c1) in enumerate(items):
        for n2, c2 in items[i + 1:]:
            d = lab_distance(c1, c2)
            if d < P["colors"]["min_distance"]: probs.append(f"{n1} ({c1}) vs {n2} ({c2}): ΔE={d:.1f} < {P['colors']['min_distance']} — hard to distinguish (review)")
    return probs

# ---------------------------------------------------------------- live-figure QA
def _norm_hex(c):
    try:
        from matplotlib.colors import to_hex; return to_hex(c).upper()
    except Exception: return None

def qa_report(fig, P=None, figure_name=None):
    """Review items for a live figure: text overlaps/out-of-bounds, font sizes outside the profile, panel-label
    sequence/case, colors outside the categorical map (strict mode), equal-aspect requirement. Returns (problems, review)."""
    P = P or active(); fig.canvas.draw(); r = fig.canvas.get_renderer(); W, H = fig.bbox.width, fig.bbox.height
    exc = P["exceptions"].get(figure_name or "", {}) if figure_name else {}
    allowed = set(P["font"]["allowed_sizes"]) | set(exc.get("font_sizes", []))
    problems, review = [], []
    texts = [t for t in fig.findobj(match=lambda a: a.__class__.__name__ == "Text") if t.get_visible() and t.get_text().strip()]
    boxes = [(t, t.get_window_extent(renderer=r)) for t in texts]
    for i, (t1, b1) in enumerate(boxes):
        if b1.x0 < -1 or b1.y0 < -1 or b1.x1 > W + 1 or b1.y1 > H + 1: problems.append(f"outside figure: {t1.get_text()!r}")
        for t2, b2 in boxes[i + 1:]:
            ix = min(b1.x1, b2.x1) - max(b1.x0, b2.x0); iy = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
            if ix > 1 and iy > 1: review.append(f"possible overlap: {t1.get_text()!r} x {t2.get_text()!r} ({ix:.0f}x{iy:.0f}px)")
        sz = round(float(t1.get_fontsize()), 1)
        if allowed and sz not in allowed: problems.append(f"font size {sz} pt not in profile {sorted(allowed)}: {t1.get_text()!r}")
        fam = t1.get_fontfamily(); fam = fam[0] if isinstance(fam, (list, tuple)) else fam
        if P["font"]["require_exact_family"] and fam not in (P["font"]["family"], "sans-serif", "serif"):
            problems.append(f"font family {fam!r} differs from profile {P['font']['family']!r}: {t1.get_text()!r}")
    labels = [t.get_text() for t in texts if (t.get_gid() or "").startswith("panel-label:")
              or (re.fullmatch(r"[A-Za-z]", t.get_text()) and str(t.get_fontweight()) in ("bold", "700") and t.get_transform() is not None)]
    if labels:
        want_upper = P["panel_label"]["case"] == "upper"
        if any((l.isupper() != want_upper) for l in labels): problems.append(f"panel labels mix case / differ from profile case={P['panel_label']['case']}: {labels}")
        if P["panel_label"]["expect_sequential"]:
            seq = "".join(sorted(l.upper() for l in labels)); expect = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"[:len(seq)]
            if seq != expect: review.append(f"panel labels not sequential A..: {sorted(labels)}")
    elif len(fig.axes) > 1: review.append(f"{len(fig.axes)} axes but no panel labels found")
    if P["colors"]["strict_categorical"] and P["colors"]["categorical"]:
        known = {v.upper() for v in P["colors"]["categorical"].values()} | {"#000000", "#FFFFFF", GREY.upper()}
        used = set()
        for a in fig.findobj():
            if hasattr(a, "get_array") and getattr(a, "get_array")() is not None: continue   # colormapped data (images, mapped scatters) — not categorical encodings
            if a.__class__.__name__ in ("Colorbar", "Spine", "Line2D") and getattr(a, "get_gid", lambda: None)() and "panel-label" in (a.get_gid() or ""): continue
            for getter in ("get_color", "get_facecolor", "get_edgecolor"):
                if hasattr(a, getter):
                    try:
                        v = getattr(a, getter)()
                        if hasattr(v, "__len__") and len(v) and not isinstance(v, str) and hasattr(v[0], "__len__"):
                            for row in v: used.add(_norm_hex(row))
                        else: used.add(_norm_hex(v))
                    except Exception: pass
        unknown = sorted(u for u in used if u and u not in known and u[:7] != "#FFFFFF")
        if unknown: review.append(f"colors not in the categorical map (meaning?): {unknown[:8]}{'…' if len(unknown) > 8 else ''}")
    if exc.get("equal_aspect"):
        for i, ax in enumerate(fig.axes):
            if ax.get_aspect() not in (1, 1.0, "equal"): problems.append(f"axes[{i}] requires equal aspect per profile exception but has {ax.get_aspect()!r}")
    return problems, review

def overlap_report(fig, tol=1.0):   # kept for backward compatibility
    p, r = qa_report(fig); return p + r

def save(fig, stem, formats=None, strict=True):
    """Export per profile, run QA on the live figure and on the exported PDF, write <stem>_qa.json. stem = path without extension."""
    P = active(); stem = Path(stem); stem.parent.mkdir(parents=True, exist_ok=True)
    name = stem.name
    problems, review = qa_report(fig, P, figure_name=name)
    outs = []
    for f in (formats or P["export"]["formats"]):
        p = stem.with_suffix("." + f); fig.savefig(p); outs.append(str(p))
    pdf = stem.with_suffix(".pdf")
    if pdf.exists():
        bad = font_violations(pdf_fonts(pdf), P)
        if bad: problems.append(f"font(s) outside profile in {pdf.name}: {bad}")
    qa = {"figure": name, "profile": P.get("name"), "profile_source": P.get("_source"), "outputs": outs,
          "problems": problems, "review": review, "exceptions": P["exceptions"].get(name, {})}
    stem.with_name(name + "_qa.json").write_text(json.dumps(qa, indent=2))
    for p in problems: print(f"figstyle QA PROBLEM: {p}", file=sys.stderr)
    for p in review: print(f"figstyle QA review: {p}", file=sys.stderr)
    if problems and strict: raise RuntimeError(f"{name}: {len(problems)} QA problem(s) — see stderr ({len(review)} review item(s) in {name}_qa.json)")
    return outs

# ---------------------------------------------------------------- exported-file checks (stdlib only)
def pdf_fonts(path):
    raw = Path(path).read_bytes(); chunks = [raw]
    for m in re.finditer(rb"stream\r?\n(.*?)endstream", raw, re.S):
        try: chunks.append(zlib.decompress(m.group(1)))
        except Exception: pass
    names = set()
    for c in chunks:
        for m in re.finditer(rb"/BaseFont\s*/([A-Za-z0-9+#\-.,_]+)", c): names.add(m.group(1).decode("ascii", "replace").split("+")[-1])
    return sorted(names)

def font_violations(fonts, P=None):
    P = P or active(); fam = P["font"]["family"].replace(" ", "")
    return sorted(f for f in fonts if fam.lower() not in f.replace(" ", "").lower())

REQUIRED = {"figure": ("*.pdf",), "raster": ("*.png", "*.tif", "*.tiff"), "code": ("*.py", "*.R", "*.r", "*.sh", "*.ipynb"),
            "data": ("*_data*", "*.tsv", "*.csv", "*.txt", "DATA.md", "*_inputs.md"), "notes": ("*_notes.md", "*_legend.md", "NOTES.md")}

def package_check(d, P=None):
    P = P or active(); d = Path(d); probs = []
    if not d.is_dir(): return [f"not a directory: {d}"]
    for what, pats in REQUIRED.items():
        if not any(p for pat in pats for p in d.glob(pat)): probs.append(f"missing {what} ({'/'.join(pats)})")
    for f in P["export"]["formats"]:
        if not list(d.glob(f"*.{f}")): probs.append(f"missing expected export format .{f}")
    for pdf in d.glob("*.pdf"):
        bad = font_violations(pdf_fonts(pdf), P)
        if bad: probs.append(f"{pdf.name}: font(s) outside profile {P['font']['family']!r}: {bad}")
    return probs

def qa_sidecars(d):
    out = []
    for q in Path(d).glob("*_qa.json"):
        try: j = json.loads(q.read_text()); out += [f"{q.name}: PROBLEM {p}" for p in j.get("problems", [])] + [f"{q.name}: review {p}" for p in j.get("review", [])]
        except Exception as e: out.append(f"{q.name}: unreadable ({e})")
    return out

def render(pdf, dpi=150, out=None):
    """Rasterize page 1 for visual inspection. Uses pdftoppm when present; otherwise returns the sibling PNG export."""
    pdf = Path(pdf); out = Path(out) if out else pdf.with_name(pdf.stem + f"_render{dpi}.png")
    if shutil.which("pdftoppm"):
        subprocess.run(["pdftoppm", "-r", str(dpi), "-png", "-singlefile", str(pdf), str(out.with_suffix(""))], check=True); return out
    png = pdf.with_suffix(".png")
    if png.exists(): return png
    raise RuntimeError("no pdftoppm and no PNG export next to the PDF")

PROFILE_TEMPLATE = '''# figstyle.toml — project figure-style profile (overrides the hub default; keep only what differs)
name = "{name}"

[font]
family = "Arial"                 # a choice, not a rule
allowed_sizes = [6, 7, 8, 10]    # points at final size; anything else is a QA problem unless listed in [exceptions]
require_exact_family = true

[sizes]
base = 7
label = 8
tick = 6
legend = 6
panel = 10

[panel_label]
case = "upper"                   # "upper" | "lower"
weight = "bold"
expect_sequential = true

[lines]
axes_linewidth = 0.6
line_linewidth = 1.0
marker_size = 3.0

[export]
formats = ["pdf", "png"]
dpi = 600
background = "white"

[colors]
# Meaning-bound categorical colors: name the biological / statistical category, never the plotting position.
# The same category keeps the same color in every main and supplementary figure.
categorical = {{ }}             # e.g. {{ tumour = "#D55E00", normal = "#0072B2", significant = "#D55E00", ns = "#7F7F7F", up = "#D55E00", down = "#0072B2" }}
sequential = "viridis"           # one sequential map for magnitudes
diverging = "RdBu_r"             # one diverging map for signed quantities (zero-centred)
strict_categorical = false       # true: colors outside the map become review items in the QA sidecar
min_distance = 20.0              # minimum pairwise CIELAB distance among categorical colors (`figstyle palette`)

[table]
font = "Arial"
size = 8
borders = "horizontal"           # "horizontal" | "all" | "none"
number_format = "0.00"

[exceptions]
# documented per-figure deviations, e.g.:
# Fig3 = {{ font_sizes = [5], equal_aspect = true, note = "dense heatmap labels; equal scaling required for the 2-D density" }}
'''

NOTES_TEMPLATE = """# {name} — notes and legend draft

## Legend (draft — keep synchronized with the plotted data; never invent n, tests, or conditions)
**{name}. <title>.** **A.** <panel A>. **B.** <panel B>.
Data: <source paths / accessions>. n = <real sample sizes>. Statistics: <real tests, or 'none'>.
Error bars: <definition, or 'none'>. Abbreviations: <...>. Colors: <category -> color, as in figstyle.toml>.

## Inputs
- data: {name}_data.tsv (or a stable reference + sha256 + extraction command for large/immutable inputs)

## Method / design notes
- environment: <environment + figstyle>
- parameters: <...>
- design decisions (category colors, axis choices incl. any symmetric/equal-aspect rationale, style exceptions): <...>

## Reproduce
    <exact command, e.g.: python3 {name}.py>
"""

def cli():
    a = sys.argv[1:]
    if not a or a[0] in ("-h", "--help", "help"): print(__doc__); return 0
    cmd, args = a[0], a[1:]
    prof_path = None
    if "--profile" in args:
        i = args.index("--profile"); prof_path = args[i + 1]; args = args[:i] + args[i + 2:]
    P = load_profile(prof_path)
    if cmd == "fonts":
        bad = 0
        for p in args:
            fonts = pdf_fonts(p); v = font_violations(fonts, P)
            print(f"{p}: {', '.join(fonts) or '(no fonts found)'}")
            if v: print(f"  OUTSIDE PROFILE ({P['font']['family']}): {', '.join(v)}"); bad = 1
        return bad
    if cmd == "check":
        bad = 0
        for d in args or ["."]:
            probs = package_check(d, P); side = qa_sidecars(d)
            print(f"{d}: " + ("OK" if not probs else "; ".join(probs)) + (("\n  " + "\n  ".join(side)) if side else ""))
            bad |= bool(probs) or any(s.split(": ", 1)[1].startswith("PROBLEM") for s in side)
        return bad
    if cmd == "init":
        for d in args:
            d = Path(d); name = d.name; d.mkdir(parents=True, exist_ok=True); notes = d / f"{name}_notes.md"
            if notes.exists(): print(f"{notes} exists — left untouched")
            else: notes.write_text(NOTES_TEMPLATE.format(name=name)); print(f"scaffolded {notes}")
        return 0
    if cmd == "profile":
        if "--write" in args:
            out = Path(args[args.index("--write") + 1])
            if out.exists(): print(f"{out} exists — left untouched"); return 1
            out.write_text(PROFILE_TEMPLATE.format(name=out.parent.parent.name if out.parent.name == "manuscript" else out.parent.name)); print(f"wrote {out}"); return 0
        print(json.dumps({k: v for k, v in P.items()}, indent=2, ensure_ascii=False)); return 0
    if cmd == "palette":
        probs = palette_report(P); cats = P["colors"]["categorical"] or {f"cycle{i}": c for i, c in enumerate(P["colors"]["cycle"])}
        print(f"profile {P['name']} ({P['_source']}): {len(cats)} categorical colors; sequential={P['colors']['sequential']} diverging={P['colors']['diverging']}")
        for n, c in cats.items(): print(f"  {n:16} {c}")
        for p in probs: print("  review: " + p)
        return 0
    if cmd == "render":
        dpi = int(args[args.index("--dpi") + 1]) if "--dpi" in args else 150
        for p in [x for x in args if not x.startswith("--") and not x.isdigit()]: print(render(p, dpi))
        return 0
    print(f"unknown command: {cmd}", file=sys.stderr); return 2

if __name__ == "__main__":
    sys.exit(cli())
