# scRNA-seq Donor Pseudobulk Starter (`R` + `Python`)

**One-page decision sheet and runnable starter templates for donor-level differential expression in single-cell RNA-seq (`Seurat v5 + DESeq2` and `decoupleR + PyDESeq2`), plus an illustrative synthetic null simulation demonstrating pseudoreplication inflation.**

Companion code for CodingGenes:
- YouTube explainer: [Why Single-Cell P-Values Lie: Pseudoreplication & Pseudobulk](https://www.youtube.com/watch?v=eaLr6N0tM4o)
- Detailed guide: [Pseudobulk Differential Expression in DESeq2 and PyDESeq2: Donors Are the Replicates](https://codinggenes.com/blog/pseudobulk-differential-expression-seurat-pydeseq2/)
- Free weekly bioinformatics newsletter: [codinggenes.com/newsletter](https://codinggenes.com/newsletter/)

---

## Core Rule

When a treatment, genotype, or disease state applies to **patients, animals, or independent wells**, the **biological sample** is the unit of replication, not the individual cell.

Pooling `18,000` single cells across `6` donors into a cell-level rank test (`FindMarkers()` or `scanpy.tl.rank_genes_groups()`) ignores within-donor correlation and treats correlated subsamples as independent observations. Sum unscaled raw integer `UMI` (unique molecular identifier) counts per `(donor_id, cell_type)` first, then fit a sample-level negative-binomial generalized linear model (`NB-GLM`).

---

## Illustrative Synthetic Null Simulation (`seed=20261215`)

Run `python/simulate_pseudoreplication_demo.py` to test a simulated null cohort of **6 donors** (`3 Control` vs. `3 Treated`, `3,000` cells per donor = `18,000` cells total across `500` genes) with **zero true treatment difference** and donor-level baseline variance:

| Method | Replicate unit tested | Null genes `p < 0.05` | Null genes `BH FDR < 0.05` | Example gene (`Gene_086`) |
| :--- | :--- | :---: | :---: | :--- |
| **Naive cell-level Mann-Whitney U** | `18,000` pooled cells | `440 / 500` (`88.0%`) | `439 / 500` (`87.8%`) | `p = 1.000e-300` (`FDR = 1.667e-298`) |
| **Donor pseudobulk Welch t-test** | `6` biological donors (`sum` raw counts) | `19 / 500` (`3.8%`) | `0 / 500` (`0.0%`) | `p = 0.1249` (`FDR = 0.9710`) |

*Note: Numbers above are generated directly by `python/simulate_pseudoreplication_demo.py --seed 20261215` (illustrative synthetic null cohort).*

---

## Method Selection Table

| Method | Independent unit (`n`) | Best use case | Main limitation or requirement |
| :--- | :--- | :--- | :--- |
| **Cell-level rank test** (`FindMarkers` / `rank_genes_groups`) | Pooled cells inside a cluster | Finding cell-type markers inside **one** sample | Inflates false positives across multi-donor contrasts [1, 2] |
| **Donor pseudobulk NB-GLM** (`DESeq2` / `PyDESeq2`) | Biological replicates (`donors`, `animals`, `wells`) | Comparing disease, treatment, or genotype across samples [1, 3, 4] | Requires at least `3–4` donors per group; keep `>= 15` cells and `>= 1,000` UMIs per donor profile |
| **Hierarchical mixed model** (`GLMM` with donor random effect) | Cells nested within donors | Modeling cell-level continuous covariates in large cohorts [2] | Higher compute cost; convergence can be sensitive in small donor cohorts |

---

## 4-Point Prompting Checklist for AI Coding Assistants

Before accepting differential expression code from an LLM, require all four constraints in your prompt:
1. **Replicate column:** Name the independent donor column explicitly (`donor_id`).
2. **Cell-state stratification:** Subset or stratify by cell type (`cell_type`) so composition shifts do not masquerade as expression changes.
3. **Raw integer counts:** Sum unscaled integer `UMI` counts (`counts` layer), never log-normalized or scaled matrices.
4. **Technical covariates + QC:** Include batch covariates (`~ batch + condition`), check donor-level variance-stabilized PCA, and inspect per-donor strips before interpreting `p`-values.

---

## Quickstart

### 1. Run the synthetic null demonstration (`numpy` + `scipy`)

```bash
pip install -r requirements.txt
python python/simulate_pseudoreplication_demo.py --plot pseudoreplication_demo.png
```

### 2. Run production Python pseudobulk (`decoupleR` + `PyDESeq2`)

See [`python/pseudobulk_pydeseq2.py`](python/pseudobulk_pydeseq2.py) for raw-layer aggregation (`dc.get_pseudobulk(..., layer="counts", mode="sum", min_cells=15, min_counts=1000)`), donor-level `DeseqDataSet`, empirical Bayes shrinkage, and `VST` PCA QC.

### 3. Run production R pseudobulk (`Seurat v5` + `DESeq2`)

See [`r/pseudobulk_deseq2.R`](r/pseudobulk_deseq2.R) for `Seurat::AggregateExpression(..., layer="counts", return.seurat=FALSE)`, donor metadata alignment, `DESeqDataSetFromMatrix()`, `lfcShrink(..., type="apeglm")`, and `vst()` PCA QC.

---

## References

1. Squair JW, Gautier M, Kathe C, Anderson MA, James ND, Hutson TH, et al. *Confronting false discoveries in single-cell differential expression.* **Nature Communications** 12, 5692 (2021). DOI: `10.1038/s41467-021-25960-2`
2. Zimmerman KD, Espeland MA, Langefeld CD. *A practical solution to pseudoreplication bias in single-cell studies.* **Nature Communications** 12, 738 (2021). DOI: `10.1038/s41467-021-21038-1`
3. Love MI, Huber W, Anders S. *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.* **Genome Biology** 15, 550 (2014). DOI: `10.1186/s13059-014-0550-8`
4. Muzellec B, Telenczuk M, Cabeli V, Andreux M. *PyDESeq2: a python package for bulk RNA-seq differential expression analysis.* **Bioinformatics** 39(9), btad547 (2023). DOI: `10.1093/bioinformatics/btad547`
5. Badia-i-Mompel P, Velez Santiago J, Braunger J, Geiss C, Dimitrov D, Muller-Dott S, et al. *decoupleR: ensemble of computational methods to infer biological activities from omics data.* **Bioinformatics Advances** 2(1), vbac016 (2022). DOI: `10.1093/bioadv/vbac016`
6. Satija Lab. *Seurat v5 Official Vignette: Differential expression testing (ifnb human PBMC dataset)* (2024).
