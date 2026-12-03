"""discovery_s4 / spatial / 00b: larger crops (top 60% of each hires image; images only, no expression) for lesion marking."""
import os  # GLIA_* path variables (publication export)
import gzip, glob, io, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
D = os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/spatial/GSE313407"); OUT = sys.argv[1]
lab = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[2]))
fs = sorted(glob.glob(f"{D}/*tissue_hires_image.png.gz"))
for s in range(0, len(fs), 4):
    fig, axs = plt.subplots(2, 2, figsize=(16, 10))
    for ax, f in zip(axs.ravel(), fs[s:s + 4]):
        im = np.asarray(Image.open(io.BytesIO(gzip.open(f).read()))); h, w = im.shape[:2]
        ax.imshow(im[: int(.6 * h), int(.2 * w):]); g = f.split("/")[-1].split("_")[0]
        xs = np.arange(0.2, 1.0001, 0.05); ys = np.arange(0, 0.6001, 0.05)
        ax.set_xticks((xs - .2) * w); ax.set_xticklabels([f"{x:.2f}" for x in xs], fontsize=7, rotation=90)
        ax.set_yticks(ys * h); ax.set_yticklabels([f"{y:.2f}" for y in ys], fontsize=7)
        ax.grid(color="cyan", lw=0.3); ax.set_title(f"{g} {lab[g].split(', ')[-1]}", fontsize=10)
    for ax in axs.ravel()[len(fs[s:s+4]):]: ax.axis("off")
    fig.tight_layout(); fig.savefig(f"{OUT}/crop_{s//4+1}.png", dpi=90); plt.close(fig)
print("ok")
