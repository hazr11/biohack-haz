"""
Imperial BioHack - Helical track
Step 1: inspect the IBDverse atlas and write a focus-cell subset.

Reads from ~/Desktop, writes to ~/biohack (a plain local folder, so nothing
gets dragged into iCloud/Drive syncing).

    python 01_inspect.py

Outputs in ~/biohack:
    IBDverse_focus.h5ad   fibroblasts + macrophages + monocytes only
    inspect_report.txt    everything printed below, to paste back
"""

import sys
from pathlib import Path

import anndata as ad
import pandas as pd

FILENAME = "IBDverse_TI_atlas_300k_cells.h5ad"
OUTDIR = Path(__file__).resolve().parent.parent / "data"

# Look on the Desktop first, then a few other likely spots.
def locate():
    candidates = [
        Path.home() / "Desktop" / FILENAME,
        Path(__file__).resolve().parent.parent / "data" / FILENAME,
        Path.cwd() / FILENAME,
    ]
    for p in candidates:
        if p.exists():
            return p
    hits = sorted(Path.home().glob(f"**/{FILENAME}"))
    if hits:
        return hits[0]
    sys.exit(f"Could not find {FILENAME}. Checked Desktop, ~/biohack and cwd.")


_lines = []
def say(*args):
    msg = " ".join(str(a) for a in args)
    print(msg, flush=True)
    _lines.append(msg)


DATA = locate()
OUTDIR.mkdir(exist_ok=True)

say(f"Reading : {DATA}")
say(f"Writing : {OUTDIR}")
say(f"Size    : {DATA.stat().st_size / 1e9:.2f} GB")

# backed='r' keeps the 2GB matrix on disk - only metadata comes into RAM.
a = ad.read_h5ad(DATA, backed="r")
say(f"\nShape: {a.shape[0]:,} cells x {a.shape[1]:,} genes")
say(f"\nobs columns: {list(a.obs.columns)}")
say(f"var columns: {list(a.var.columns)}")

# ------------------------------------------------------------- metadata
for col in ["condition", "cohort", "disease_status", "ti_ses_inflamed",
            "category", "sex", "age_binned_10"]:
    if col in a.obs.columns:
        say(f"\n--- {col} ---")
        say(a.obs[col].value_counts().to_string())

say("\n--- all cell type labels ---")
say(a.obs["label"].value_counts().to_string())

# ------------------------------------------------------------- donors
say(f"\nDonors: {a.obs['individual_id'].nunique()}")

if {"condition", "cohort"} <= set(a.obs.columns):
    say("\n--- donors per condition x cohort (your held-out split) ---")
    say(a.obs.groupby(["condition", "cohort"], observed=True)["individual_id"]
          .nunique().unstack(fill_value=0).to_string())

    say("\n--- cells per condition x cohort ---")
    say(pd.crosstab(a.obs["condition"], a.obs["cohort"]).to_string())

    say("\n--- cells per donor ---")
    per_donor = a.obs["individual_id"].value_counts()
    say(f"min {per_donor.min():,}  median {int(per_donor.median()):,}  "
        f"max {per_donor.max():,}")

# ------------------------------------------------------------- genes
say("\n--- gene id sanity ---")
say(f"var_names unique: {a.var_names.is_unique}")
suffixed = [g for g in a.var_names if g.endswith("-1")]
say(f"symbols with '-1' suffix (not real symbols - submit Ensembl instead): "
    f"{len(suffixed)}")
say(f"examples: {suffixed[:8]}")

paper_genes = ["ITGA4", "JAK2", "STAT1", "STAT2", "STAT3", "NOD2", "OSM",
               "OSMR", "PTPN1", "PTPN2", "LRRK2", "PTAFR", "CD163", "SOD2",
               "S100A8", "S100A9", "CXCL9", "CXCL10", "CCL3", "CCL4",
               "RNF186", "HNF4A", "PDLIM5", "COL1A1", "FAP", "PDPN"]
present = [g for g in paper_genes if g in a.var_names]
missing = [g for g in paper_genes if g not in a.var_names]
say(f"\npaper genes found ({len(present)}/{len(paper_genes)}): {present}")
if missing:
    say(f"NOT FOUND: {missing}")

# ------------------------------------------------------------- subset
# Match populations by name so a spelling difference can't silently drop one.
mask = a.obs["label"].astype(str).str.contains(
    "Fibroblast|Macrophage|Monocyte", case=False, na=False)

say(f"\n--- focus cells matched: {int(mask.sum()):,} ---")
say(a.obs.loc[mask, "label"].value_counts().to_string())

say("\n--- focus donors per condition ---")
say(a.obs[mask].groupby("condition", observed=True)["individual_id"]
      .nunique().to_string())

out_path = OUTDIR / "IBDverse_focus.h5ad"
say(f"\nWriting {out_path} ...")
sub = a[mask].to_memory()          # pulls only these rows into RAM
sub.write_h5ad(out_path)
say(f"Done: {out_path.stat().st_size / 1e9:.2f} GB, "
    f"{sub.n_obs:,} cells x {sub.n_vars:,} genes")

report = OUTDIR / "inspect_report.txt"
report.write_text("\n".join(_lines))
say(f"\nReport: {report}")
say("Paste that file back to Claude.")