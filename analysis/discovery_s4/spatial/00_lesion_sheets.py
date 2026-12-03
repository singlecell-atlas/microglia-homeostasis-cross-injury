"""discovery_s4 / spatial / 00: contact sheets of the deposited hires tissue images (no expression data) for blind lesion-centre marking (plan S, landmark)."""
import os  # GLIA_* path variables (publication export)
import gzip, glob, io, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
D = os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/spatial/GSE313407"); OUT = sys.argv[1]
lab = dict(l.rstrip("\n").split("\t") for l in open(sys.argv[2]))
fs = sorted(glob.glob(f"{D}/*tissue_hires_image.png.gz"))
for s in range(0, len(fs), 6):
    fig, axs = plt.subplots(2, 3, figsize=(15, 10))
    for ax, f in zip(axs.ravel(), fs[s:s + 6]):
        im = Image.open(io.BytesIO(gzip.open(f).read())); w, h = im.size
        ax.imshow(im); g = f.split("/")[-1].split("_")[0]
        ax.set_xticks(np.linspace(0, w, 11)); ax.set_xticklabels([f"{x:.1f}" for x in np.linspace(0, 1, 11)], fontsize=7)
        ax.set_yticks(np.linspace(0, h, 11)); ax.set_yticklabels([f"{x:.1f}" for x in np.linspace(0, 1, 11)], fontsize=7)
        ax.grid(color="cyan", lw=0.3); ax.set_title(f"{g} {lab[g].split(', ')[-1]} ({w}x{h})", fontsize=9)
    for ax in axs.ravel()[len(fs[s:s+6]):]: ax.axis("off")
    fig.tight_layout(); fig.savefig(f"{OUT}/sheet_{s//6+1}.png", dpi=80); plt.close(fig)
print("ok")
