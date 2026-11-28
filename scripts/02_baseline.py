"""
Imperial BioHack - Helical track
Step 2: donor-level pseudobulk differential expression baseline.

This is the floor you must beat. On Helical's published benchmark a DESeq2-style
baseline scores ~3.6 Recovery@100; their full Virtual Lab scores 14.4.

Key design choices, all defensible in the rationale:
  * Aggregate counts to ONE profile per donor (per cell type). The donor is the
    unit of replication - 343 biopsies, not 300,000 cells. Cell-level tests
    inflate significance enormously.
  * Fit on Discovery donors only, then check the same genes in Replication.
    That split is the atlas authors' own, so it is independent by construction.
  * Report per-cell-type as well as pooled, because ITGA4+ macrophages are where
    the source paper found the strongest inflammatory signal.

    ~/biohack-env/bin/python 02_baseline.py

Outputs in ~/biohack:
    baseline_ranked.csv     pooled ranking, best first
    baseline_percelltype.csv  per focus population
    baseline_report.txt
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
import anndata as ad

BIO = Path(__file__).resolve().parent.parent / "data"
DATA = BIO / "IBDverse_focus.h5ad"
CHUNK = 10_000           # cells per read block - keeps peak RAM low

_lines = []
def say(*a):
    m = " ".join(str(x) for x in a)
    print(m, flush=True)
    _lines.append(m)


if not DATA.exists():
    sys.exit(f"Missing {DATA}. Run 01_inspect.py first.")

a = ad.read_h5ad(DATA, backed="r")
obs = a.obs.copy()
genes = a.var_names.to_numpy()
ensembl = a.var["gene_ids"].to_numpy() if "gene_ids" in a.var else genes

say(f"{a.n_obs:,} cells x {a.n_vars:,} genes")
say(f"donors: {obs['individual_id'].nunique()}")

# ------------------------------------------------------------------
# Pseudobulk: sum raw UMI counts within each (donor, cell type) group.
# Summing counts is the correct aggregation - averaging normalised values
# weights a donor's few cells the same as another's thousands.
# ------------------------------------------------------------------
obs["donor"] = obs["individual_id"].astype(str)
obs["ct"] = obs["label"].astype(str)
obs["group"] = obs["donor"] + "||" + obs["ct"]

group_names = pd.Index(obs["group"].unique())
group_idx = pd.Series(np.arange(len(group_names)), index=group_names)
row_group = group_idx.loc[obs["group"]].to_numpy()

say(f"pseudobulk groups (donor x cell type): {len(group_names):,}")

sums = np.zeros((len(group_names), a.n_vars), dtype=np.float64)

for start in range(0, a.n_obs, CHUNK):
    stop = min(start + CHUNK, a.n_obs)
    X = a[start:stop].to_memory().X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    g = row_group[start:stop]
    # one-hot (n_groups x chunk) @ (chunk x genes) = summed counts per group
    onehot = sp.csr_matrix(
        (np.ones(stop - start), (g, np.arange(stop - start))),
        shape=(len(group_names), stop - start),
    )
    sums += (onehot @ X).toarray()
    print(f"  aggregated {stop:,}/{a.n_obs:,}", end="\r", flush=True)

print()
pb = pd.DataFrame(sums, index=group_names, columns=genes)

meta = (obs.drop_duplicates("group")
           .set_index("group")[["donor", "ct", "condition", "cohort"]]
           .loc[pb.index])
n_cells = obs.groupby("group", observed=True).size().loc[pb.index]
meta["n_cells"] = n_cells.to_numpy()

# Groups built from very few cells are noise - drop them.
MIN_CELLS = 10
keep = meta["n_cells"] >= MIN_CELLS
say(f"dropping {int((~keep).sum()):,} groups with <{MIN_CELLS} cells; "
    f"{int(keep.sum()):,} remain")
pb, meta = pb[keep], meta[keep]

# CPM + log1p. Library size differs hugely between groups.
lib = pb.sum(axis=1).replace(0, np.nan)
logcpm = np.log1p(pb.div(lib, axis=0) * 1e6)


def contrast(mat, md, cases, controls, label):
    """Welch t-test per gene between two donor groups. Returns ranked frame."""
    ci = md["condition"].isin(cases).to_numpy()
    ki = md["condition"].isin(controls).to_numpy()
    if ci.sum() < 3 or ki.sum() < 3:
        return None
    A, B = mat.to_numpy()[ci], mat.to_numpy()[ki]
    t, p = stats.ttest_ind(A, B, axis=0, equal_var=False, nan_policy="omit")
    lfc = A.mean(axis=0) - B.mean(axis=0)
    # Detection filter: gene must be seen in a reasonable share of samples.
    det = ((mat.to_numpy() > 0).mean(axis=0) >= 0.10)
    out = pd.DataFrame({
        "gene": mat.columns, "ensembl": ensembl,
        "t": t, "p": p, "logFC": lfc, "detected": det,
        "n_case": int(ci.sum()), "n_ctrl": int(ki.sum()), "contrast": label,
    })
    out = out[out["detected"] & out["p"].notna()].copy()
    # Rank on absolute t: combines effect size and consistency across donors.
    out["score"] = out["t"].abs()
    return out.sort_values("score", ascending=False)


# ------------------------------------------------------------------
# Pooled across all focus cells, Discovery only, then replicate.
# ------------------------------------------------------------------
donor_pb = pb.groupby(meta["donor"].to_numpy()).sum()
dmeta = (meta.drop_duplicates("donor").set_index("donor")
             [["condition", "cohort"]].loc[donor_pb.index])
dlog = np.log1p(donor_pb.div(donor_pb.sum(axis=1), axis=0) * 1e6)

disc = dmeta["cohort"] == "Discovery"
repl = dmeta["cohort"] == "Replication"

say("\n=== pooled: CD_inflamed vs Healthy ===")
d = contrast(dlog[disc.to_numpy()], dmeta[disc], ["CD_inflamed"], ["Healthy"],
             "CD_inflamed_vs_Healthy")
r = contrast(dlog[repl.to_numpy()], dmeta[repl], ["CD_inflamed"], ["Healthy"],
             "CD_inflamed_vs_Healthy")

merged = d.merge(r[["gene", "t", "logFC", "p"]], on="gene",
                 suffixes=("_disc", "_repl"))
# Replicated = same direction in both cohorts. This is the honest filter.
merged["replicates"] = np.sign(merged["t_disc"]) == np.sign(merged["t_repl"])
merged = merged.sort_values("score", ascending=False)

say(f"genes tested: {len(merged):,}")
say(f"top-100 that replicate in direction: "
    f"{int(merged.head(100)['replicates'].sum())}/100")
say("\ntop 25:")
say(merged.head(25)[["gene", "t_disc", "logFC_disc", "t_repl", "replicates"]]
        .to_string(index=False))

# Where do the source paper's genes land?
paper = ["ITGA4", "JAK2", "STAT1", "STAT3", "NOD2", "OSM", "OSMR", "PTPN2",
         "LRRK2", "PTAFR", "CD163", "S100A8", "S100A9", "CXCL9", "CXCL10"]
ranks = merged.reset_index(drop=True)
say("\n=== where the paper's genes rank in this baseline ===")
for g in paper:
    hit = ranks.index[ranks["gene"] == g]
    say(f"  {g:<8} rank {int(hit[0]) + 1:>6}" if len(hit)
        else f"  {g:<8} not tested (below detection)")

merged.to_csv(BIO / "baseline_ranked.csv", index=False)
say(f"\nwrote {BIO / 'baseline_ranked.csv'}")

# ------------------------------------------------------------------
# Per cell type - ITGA4+ macrophages especially.
# ------------------------------------------------------------------
rows = []
for ct in meta["ct"].unique():
    m = meta["ct"] == ct
    sub_log, sub_meta = logcpm[m.to_numpy()], meta[m]
    res = contrast(sub_log, sub_meta, ["CD_inflamed"], ["Healthy"], ct)
    if res is None:
        say(f"\n{ct}: too few donors, skipped")
        continue
    res["cell_type"] = ct
    rows.append(res.head(200))
    say(f"\n{ct}  (n_case={res['n_case'].iloc[0]}, "
        f"n_ctrl={res['n_ctrl'].iloc[0]})")
    say("  top 10: " + ", ".join(res.head(10)["gene"]))

if rows:
    pd.concat(rows).to_csv(BIO / "baseline_percelltype.csv", index=False)
    say(f"\nwrote {BIO / 'baseline_percelltype.csv'}")

(BIO / "baseline_report.txt").write_text("\n".join(_lines))
say(f"\nreport: {BIO / 'baseline_report.txt'}")
