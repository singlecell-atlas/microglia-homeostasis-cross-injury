#!/usr/bin/env python3
"""discovery_s4 / spatial / 06 (plan stage4d §6): gridded tissue-image sheets of GSE254161 (photothrombosis) for marking lesion
centres from the image only, before any expression file is opened. Grid in hires-image pixels."""
import sys, glob, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
src = sys.argv[1]; out = os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "results/discovery_s4/stage4d/spatial_landmarks")
for f in sorted(glob.glob(f"{src}/*hires_image.png")):
    im = Image.open(f); w, h = im.size
    fig, ax = plt.subplots(figsize=(10, 10 * h / w)); ax.imshow(im)
    for v in range(0, max(w, h), 100):
        ax.axvline(v, color="cyan", lw=0.3); ax.axhline(v, color="cyan", lw=0.3)
    ax.set_xticks(range(0, w, 200)); ax.set_yticks(range(0, h, 200)); ax.tick_params(labelsize=6)
    ax.set_title(os.path.basename(f), fontsize=8); fig.savefig(f"{out}/{os.path.basename(f).replace('_tissue_hires_image.png', '_sheet.jpg')}", dpi=110, bbox_inches="tight"); plt.close(fig)
    print(f, w, h)
