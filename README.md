# Imperial BioHack 2026 — Helical track — team Underdogs

Rank the top 100 drug targets for Crohn's disease from single-cell data.

**Deadline: Sun 29 Nov, 12:00 GMT+1 on the dashboard — treat as 11:00 London until confirmed.**

---

## The task in plain terms

A pharma company wants to know which genes to aim a new Crohn's drug at. We get
gene activity measured in individual cells from gut biopsies of 343 people
(232 healthy, 111 with Crohn's). We hand back 100 genes, ranked best first.

Helical scores us against a hidden list of IBD targets they built from genetic,
clinical and experimental evidence.

### Scoring

| Component | Weight | What it rewards |
|---|---|---|
| Hit recovery (35) + ranking quality (15) | **50%** | Overlap with the hidden list; best targets ranked high |
| Functional score | **25%** | Covering the different *mechanisms* of the disease, not just hitting gene names |
| Biological rationale | **25%** | Data use, model use, ranking logic, genes deliberately avoided, one worked example |

**The three pull in different directions.** Overlap rewards safe, well-evidenced
genes. The functional score rewards spread across mechanisms — 100 genes all from
the inflammation axis would score well on overlap and badly on function. So the
list is a *portfolio*: top ~20 highest-confidence and carefully ranked, middle
deliberately spread across mechanisms, tail for defensible novelty.

### Submission (all replaceable until the deadline)
- `top_100.csv` — rank + gene per row. **Use Ensembl IDs**, not symbols (see Gotchas)
- Biological rationale — ~half a page, typed into the dashboard
- Demo video, 3 mins — **optional**, submitted as a link. Differentiator, not a gate

---

## The key insight

Helical published a benchmark of this exact task on their homepage:
Recovery@100 against Open Targets top-5% evidence, averaged over 7 indications.

| Method | Score |
|---|---|
| DESeq2 baseline | 3.6 |
| Reasoning models | 7.5 |
| Agentic co-scientists | 8.3 |
| Fine-tuned Geneformer | 10 |
| **Helical Virtual Lab** | **14.4** |

The leaderboard baseline here is differential expression — about 3.6. Most teams
will land there. The jump from 10 to 14.4 comes from **combining several signals
and then checking candidates against outside evidence**, not from a better single
model. That is the shape of the method to build.

Their published 4-step workflow (helical.bio homepage), worth mirroring in the rationale:
1. Evaluate foundation models on held-out data
2. Post-train on the disease data
3. Run target workflows to produce ranked candidates
4. **Assess candidates against genetics, experimental and literature evidence**

---

## The data

`IBDverse_TI_atlas_300k_cells.h5ad` — 300,000 cells × 33,538 genes, 343 donors.
From Krzak et al., *Nature Genetics* 2026, doi:10.1038/s41588-026-02634-7.
Open full text: https://www.medrxiv.org/content/10.1101/2023.09.06.23295056v2.full

**Not in this repo** — it is 2.16 GB and the organisers ask that it is not put in
a public repository. Download it, keep it local, work from `~/biohack/`.

### Focus cell types (kept at natural abundance; everything else was capped)

| Population | Cells |
|---|---|
| Macrophages CD163-lo | 20,343 |
| Monocytes S100A8/9+ | 12,496 |
| Macrophages ITGA4+ | 12,298 |
| Macrophages CD163-hi | 11,336 |
| Fibroblasts | 7,738 |
| Monocytes SOD2+ | 2,421 |
| Macrophages CCL3/4+ CXCL9/10+ | 2,373 |
| **Total** | **69,005** |

**These are the populations the source paper found carry Crohn's genetic risk.**
The organisers did not pick them arbitrarily.

### Donor split (the atlas authors' own, use as held-out)

| condition | Discovery | Replication |
|---|---|---|
| Healthy | 114 | 118 |
| CD_uninflamed | 28 | 19 |
| CD_inflamed | 29 | 35 |

---

## Gotchas

**The donor is the unit of replication, not the cell.** 343 biopsies, not 300,000
independent observations. Splitting at the cell level puts cells from the same
person in both train and test — the model learns to recognise the person, and the
score looks far better than it is. Aggregate to one profile per donor.

**Submit Ensembl IDs.** 24 gene symbols are duplicated with a `-1` suffix
(e.g. `RGS5-1`). Those are not real symbols and will not match the hidden list.
`var['gene_ids']` has proper Ensembl IDs for every gene.

**Use `condition`, not `disease_status`.** `condition` gives the clean three-way
split. The `ti_ses_inflamed` column labels healthy donors "uninflamed", so it
mixes healthy controls with quiescent Crohn's.

**Only the 7 focus populations are at natural abundance.** Dozens of other labels
sit at exactly 5,742 cells — the subsampling cap. Cell-abundance comparisons are
only valid within the focus populations. Saying why you restricted it is a
rationale point.

**Replication caution.** The paper reports that SOD2+ monocytes and
CCL3/4+ CXCL9/10+ macrophages replicated poorly on fold-change. Check signal
across the Discovery/Replication split.

---

## Seed genes from the source paper

All 26 confirmed present in the matrix.

| Gene | Where | Why |
|---|---|---|
| ITGA4 | ITGA4+ macrophages | Target of vedolizumab |
| JAK2 | ITGA4+ macrophages | Most overexpressed gene in that population |
| STAT1/2/3 | ITGA4+ macrophages | JAK-STAT leading edge |
| NOD2 | Monocytes, ITGA4+/CXCL9-10+ | Classic CD risk gene — **no differential expression in CD** |
| OSM | SOD2+ / S100A8-9+ monocytes, CXCL9/10+ macs | Sole source; see worked example |
| OSMR | Fibroblasts, endothelial, pericytes | Receptor side |
| PTPN1, PTPN2 | ITGA4+ macrophages | Negative regulators |
| LRRK2, PTAFR | Inflammatory monocytes/macs | Known CD susceptibility genes |
| CD163, SOD2, S100A8/9, CXCL9/10, CCL3/4 | Population markers | |
| RNF186, HNF4A, PDLIM5 | Non-immune | IBD effector genes |
| COL1A1, FAP, PDPN | Fibroblasts | Markers co-expressed with OSMR |

**Genes to consider excluding:** HLA family, B2M, and interferon-response genes
light up in any inflamed tissue. Largely undruggable consequences rather than
drivers. Excluding them *and saying so* turns a risk into rationale points.

---

## Worked example target: OSM / OSMR

The rationale explicitly requires one example. OSM is the strongest available:

- **Connects both focus compartments.** OSM is made *only* by the monocyte and
  CXCL9/10+ macrophage populations; its receptor OSMR sits on fibroblasts. One
  axis spanning both — likely why fibroblasts were included despite carrying no
  heritability signal of their own.
- **Mechanism:** OSM on stromal cells induces IL6, CXCL9, CXCL10 — amplifying inflammation.
- **Unmet need:** high pre-treatment OSM is linked to anti-TNF failure.
- **Druggable:** secreted cytokine + surface receptor, the easiest class to hit.
- **Endorsed by the paper's authors** as biomarker and therapeutic target.
- **Not already drugged in IBD**, unlike TNF, IL-12/23, integrins, JAK.

---

## Pipeline

| Script | Does | Output |
|---|---|---|
| `scripts/01_inspect.py` | Reads the atlas, reports structure, writes the focus subset | `~/biohack/IBDverse_focus.h5ad` |
| `scripts/02_baseline.py` | Donor-level pseudobulk differential expression, Discovery→Replication | `baseline_ranked.csv` |

### Setup

```bash
/opt/anaconda3/bin/python -m venv ~/biohack-env
source ~/biohack-env/bin/activate
pip install anndata scanpy

mkdir -p ~/biohack
# put IBDverse_TI_atlas_300k_cells.h5ad on the Desktop, then:
python scripts/01_inspect.py
python scripts/02_baseline.py
```

A clean venv matters: installing `anndata` into Anaconda base upgrades numpy to
2.x and breaks every package compiled against numpy 1 (h5py, xarray, numba...).

---

## Credits

| Tool | Credit | Notes |
|---|---|---|
| Helical | coupon `QBJBV7ZX` | 33 credits in account. Embedding 69k focus cells ≈ 1.3 credits |
| Claude API | $100 each | |
| Amass | $250/team | One person claims, once. Questions in Claude are free; credits pay for API calls from code |
| Modal | $200/participant, code `RXV-AQW-BBZ` | Needs a card on file to unlock GPU |
| Nebius | compute | dev.nebius.com/builders |
| Devin | $200 Max, 1 month | |
| Tamarind, ThinkCell | — | Redemption steps unknown |

---

## Open questions — ask a mentor

1. **Deadline: 11:00 or 12:00 London?**
2. **Are external databases and literature allowed?** Novogaia bans runtime
   lookups explicitly; the Helical brief is silent. If allowed, the evidence
   layer is the single biggest lever. **Changes the whole method.**
3. **What does "avoiding certain genes" mean?**
4. Does the two-submission / leaderboard mechanic still apply?

---

## Contacts (Discord)

General: Kirill, builder the bob · **Helical: Hayden, Donagh** · Amass: Caroline ·
Modal: Filip · Devin: Louis
