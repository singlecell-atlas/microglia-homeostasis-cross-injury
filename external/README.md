# External (third-party) inputs — not distributed

Figure 5b,c show two hematoxylin and eosin (H&E) tissue images deposited in GEO series
[GSE313407](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313407) by Kounelis-Wuillaume et al.
(*J Neurotrauma* 2026;43:461–484, doi:[10.1177/08977151251390528](https://doi.org/10.1177/08977151251390528)):

| GEO sample | Section | File |
|---|---|---|
| GSM9367525 (library L0-33043; sample 177) | CCI, 2 days | `GSM9367525_L0-33043.tissue_hires_image.png` |
| GSM9367528 (library L0-33046; sample 182) | sham, 2 days | `GSM9367528_L0-33046.tissue_hires_image.png` |

The images and their Visium scale-factor files are **not** part of this repository. Figure 5d–g are drawn from the
deposited spot coordinates on a white background, but the figure script also uses the image dimensions and scale factors
of these two sections, so redrawing Figure 5 requires the four files:

```bash
external/fetch_gse313407_images.sh            # downloads from GEO into external/GSE313407/ and checks SHA-256
# or point the figure script to your own copies:
export GLIA_GSE313407_DIR=/path/to/dir
```

`external/GSE313407/` is listed in `.gitignore`; do not commit or redistribute the downloaded files. All other figures and
all tables need no external files. The rights position of the images is described in
[THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md#figure-5b-c-he-images).
