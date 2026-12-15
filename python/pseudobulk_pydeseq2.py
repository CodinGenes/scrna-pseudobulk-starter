"""Production template for donor-level pseudobulk DE in Python (decoupleR + PyDESeq2).

Requirements:
  - Raw unscaled integer UMI counts stored in `adata.layers["counts"]`.
  - Biological replicate column (`donor_id`) and cell-type column (`cell_type`) in `adata.obs`.
  - Experimental condition (`condition`) and optional batch covariate (`batch`) in `adata.obs`.

Primary references:
  - Squair et al. (2021), Nature Communications 12, 5692
  - Muzellec et al. (2023), Bioinformatics 39(9), btad547 (PyDESeq2)
  - Badia-i-Mompel et al. (2022), Bioinformatics Advances 2(1), vbac016 (decoupleR)
"""

from __future__ import annotations

import anndata as ad
import decoupler as dc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def aggregate_raw_counts(
    adata: ad.AnnData,
    sample_col: str = "donor_id",
    groups_col: str = "cell_type",
    counts_layer: str = "counts",
    min_cells: int = 15,
    min_counts: int = 1000,
) -> ad.AnnData:
    """Sum raw integer UMI counts per (donor, cell_type) without scaling or log-transforming."""
    if counts_layer not in adata.layers:
        raise KeyError(
            f"Missing raw integer layer '{counts_layer}' in adata.layers. "
            "Negative-binomial GLMs require unnormalized integer UMI counts."
        )

    pdata = dc.get_pseudobulk(
        adata,
        sample_col=sample_col,
        groups_col=groups_col,
        layer=counts_layer,
        mode="sum",
        min_cells=min_cells,
        min_counts=min_counts,
    )
    # Enforce integer dtype required by PyDESeq2.
    pdata.X = np.asarray(np.round(pdata.X), dtype=np.int64)
    return pdata


def run_pseudobulk_pydeseq2(
    pdata: ad.AnnData,
    target_cell_type: str,
    groups_col: str = "cell_type",
    design: str = "~ batch + condition",
    contrast: tuple[str, str, str] = ("condition", "Treated", "Control"),
    min_gene_counts: int = 10,
    min_donors: int = 3,
    n_cpus: int = 4,
) -> tuple[DeseqDataSet, pd.DataFrame]:
    """Subset one cell state and fit a donor-level negative-binomial GLM with PyDESeq2."""
    sub = pdata[pdata.obs[groups_col] == target_cell_type].copy()
    if sub.n_obs < 2 * min_donors:
        raise ValueError(
            f"Too few donor profiles for '{target_cell_type}' ({sub.n_obs}). "
            "Check min_cells / min_counts or verify donor replication."
        )

    # Filter genes detected in fewer than `min_donors` pseudobulk samples.
    keep_genes = (np.asarray(sub.X) >= min_gene_counts).sum(axis=0) >= min_donors
    sub = sub[:, keep_genes].copy()

    dds = DeseqDataSet(
        adata=sub,
        design=design,
        refit_cooks=True,
        n_cpus=n_cpus,
    )
    dds.deseq2()

    ds = DeseqStats(dds, contrast=list(contrast), n_cpus=n_cpus)
    ds.summary()

    # Detect design matrix coefficient name cleanly across formulaic/patsy versions.
    dm_cols = list(dds.obsm["design_matrix"].columns)
    var, trt, ref = contrast
    candidates = [
        f"{var}[T.{trt}]",
        f"{var}[{trt}]",
        f"{var}_{trt}_vs_{ref}",
    ]
    matched = next((c for c in candidates if c in dm_cols), None)
    if matched is not None:
        ds.lfc_shrink(coeff=matched)

    res_df = ds.results_df.sort_values("padj", na_position="last")
    return dds, res_df


def plot_donor_pca(dds: DeseqDataSet, color_col: str = "condition", output_png: str | None = None) -> None:
    """Inspect donor-level principal components on variance-stabilized counts before reading p-values."""
    dds.vst(use_design=False)
    vst_mat = np.asarray(dds.layers["vst_counts"], dtype=np.float64)
    centered = vst_mat - vst_mat.mean(axis=0, keepdims=True)
    u, s, _ = np.linalg.svd(centered, full_matrices=False)
    var_exp = (s ** 2) / np.sum(s ** 2) * 100.0

    fig, ax = plt.subplots(figsize=(6.0, 4.5), dpi=160)
    groups = dds.obs[color_col].astype(str)
    for grp in sorted(groups.unique()):
        mask = groups == grp
        ax.scatter(u[mask, 0] * s[0], u[mask, 1] * s[1], s=55, label=grp)
    ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}% variance)")
    ax.set_title("Donor-level pseudobulk QC (VST PCA)")
    ax.legend(frameon=False)
    if output_png:
        fig.savefig(output_png, bbox_inches="tight")
        plt.close(fig)


if __name__ == "__main__":
    print(
        "Import aggregate_raw_counts(), run_pseudobulk_pydeseq2(), and plot_donor_pca() "
        "with an AnnData object containing raw integer UMIs in adata.layers['counts']."
    )
