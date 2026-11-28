# Progress — Hazem + Claude (Sat 28 Nov, 17:00)

## Where we are
- **Attempt 1 (expression + evidence only):** `submission/attempt1_*`. Not submitted.
- **Attempt 2 (adds the Geneformer model signal):** `submission/attempt2_top100.csv` (symbols), `attempt2_top100_ensembl.csv`, `attempt2_annotated.csv`, `attempt2_rationale.md` (~380 words). This is the recommended submission. Not submitted yet.
- **Helical runs (4.95 of the 10-credit cap spent):**
  - Geneformer `gf-12L-38M-i4096` fine-tuned on `condition`, 1 epoch (4.03 credits). Registered as `gf-12L-38M-i4096_ibd_condition` v1.
  - All 69,005 cells embedded with it (0.92 credits).
  - PerturbGen not run: it's an LPS time-course model, a weak fit for this question.

## Model signal (scripts/claude/model_signal.py)
- 50 PCs of the embeddings. Logistic regression trained on one cohort, tested on the other (no shared donors).
- Inflamed CD vs Healthy, donor-level AUROC:
  - macrophages 0.94–0.95
  - fibroblasts 0.85–0.93
  - monocytes 0.81–0.83
- Caveat: the fine-tune saw all labels, so these are optimistic.
- Within inflamed donors, compare the top vs bottom third of cells by model disease score, per cell type, paired by donor (`results/model_state_genes.csv`).
- Top genes: TNFAIP3 and CHI3L1 (fibroblasts); PTPN1, JAK3 and STAT1 (macrophages); OSM, TREM1 and S100A8/9 (monocytes).

## Attempt 2 ranking
- Score = 0.35 data + 0.10 model + 0.45 evidence + 0.10 druggable.
- All 59 tier-1/2 evidence genes are kept (`scripts/claude/select_top100.py`); the rest fill by score.
- Result: 82 evidence genes, 65 with model support, 26 mechanisms.
- Extra lymphoid genes banned (CD52, CD69, IL21R, TNFRSF18…), because high-score cells carried T-cell doublet signal.

## Data
- Subset of the IBDverse TI atlas: all fibroblasts (7,738), macrophages (46,350; 4 subtypes) and monocytes (14,917; 2 subtypes) = 69,005 cells, all 343 donors, raw counts.
- Registered on Helical as dataset `916dec75-a3b0-46a4-90fa-62e3f5033461`.
- The `.h5ad` files are not in git (gitignored, too large).

## Method (what the scripts do)
| Script | What it does |
|---|---|
| `scripts/claude/blocks.py`, `assemble.py` | Chunked subset of the 2 GB atlas to focus cells (laptop has ~3 GB RAM) |
| `scripts/claude/pseudobulk.py` | Sums raw counts per donor x cell type (subtype `label` and broad group) |
| `scripts/claude/de.py` | Per cell type: log-CPM ~ inflamed + uninflamed + sex + cohort; FDR; per-cohort fits; replication flag (same sign, \|t\|>2 in both cohorts) |
| `scripts/claude/rank.py` | Disease-state markers (paired within inflamed donors vs CD163-lo macrophages), contamination filter, junk-gene filter, evidence + druggability, final score |
| `scripts/claude/gianni_extras.py` | Ideas taken from Gianni's scripts: pooled baseline for comparison, Discovery-only -> Replication held-out check, paper-gene check |

Score = 0.45 x data (percentile of replicated inflamed-vs-healthy t, best of fibroblasts / macrophages / expanded myeloid states) + 0.45 x outside evidence (tiered genetics, approved or trial drug, experimental) + 0.10 x druggable class. Approved tier-1 targets that act mostly on cells outside our subset (ITGB7, IL12B) get a data floor of 0.7.

## Key findings
- Inflamed vs healthy, donor level: macrophages 3,397 up / 765 down; fibroblasts 654 / 279. Uninflamed CD is close to healthy.
- Discovery vs Replication agreement: t correlation among significant genes 0.86 (fibroblasts), 0.89 (macrophages). Top 200 Discovery genes reaching t>2 in Replication: macrophages 100%, ITGA4+ macrophages 86%, fibroblasts 68%.
- Composition, inflamed vs healthy (median % of focus cells): S100A8/9+ monocytes 0.4 -> 13.5; CXCL9/10+ macrophages 0 -> 1.6; ITGA4+ macrophages 11.7 -> 20.3; fibroblasts 13.1 -> 4.9.
- Example target **OSM–OSMR**: OSM up in monocytes (log2FC 4.6, FDR 0.02), OSMR up in fibroblasts (log2FC 0.94, FDR 3e-4, replicated). Matches West et al., Nat Med 2017.
- Not supported in our data: TNFSF15 (TL1A), TGFB1, TWIST1, FAP, IL11. TL1A stays on the list on drug and genetic evidence.
- Contamination: inflamed fibroblast profiles carry immune transcripts (PTPRC up 2.2 log2). Fibroblast credit is removed for genes tracking PTPRC with low baseline, and T-cell genes are banned.
- Pooled baseline (`submission/baseline_pooled_top100.csv`) is dominated by the monocyte shift and housekeeping genes (ACTB, TPM3, PSMB3). Only 11/100 are in our evidence list, vs 72/100 for ours (circular, since ours uses that list).

## Files
- `evidence/ibd_outside_evidence.csv`: 106 genes with mechanism, genetics, drug status, tier, source. Hand-curated, because Open Targets / GWAS Catalog / ChEMBL APIs are blocked from our sandbox. Genes from Gianni's paper list are marked "unverified".
- `evidence/mechanism_checklist.md`: mechanisms to cover, and genes to avoid.
- `results/de/*.csv`: per-cell-type DE tables.
- `results/ranking_full.csv`: all genes with sub-scores.
- `submission/attempt1_annotated.csv`: top 100 with sub-scores and mechanism.

## Open questions for Helical
- Which genes are meant by "avoiding certain genes"?
- Deadline: 11:00 or 12:00 UK?
- The brief says the atlas is pre-loaded, but it isn't visible in Hazem's account.
- Where do the README benchmark numbers (3.6 / 14.4) come from?
