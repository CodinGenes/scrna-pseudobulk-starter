"""Illustrative synthetic null simulation comparing cell-level DE vs. donor pseudobulk.

Generates a 6-donor single-cell RNA-seq cohort (3 Control vs. 3 Treated, 3,000 cells
per donor = 18,000 cells total across 500 genes) with ZERO true treatment effect and
realistic donor-to-donor random effects. Compares:
  1. Naive pooled cell-level Mann-Whitney U test (9,000 vs. 9,000 cells).
  2. Donor-level pseudobulk summary (sum raw integer counts per donor -> log2-CPM ->
     Welch two-sample t-test on n = 3 vs. 3 biological replicates).

Usage:
  python python/simulate_pseudoreplication_demo.py
  python python/simulate_pseudoreplication_demo.py --plot pseudoreplication_demo.png
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import numpy as np
from scipy import stats


@dataclass(frozen=True)
class SimulationSummary:
    """Summary metrics from the illustrative synthetic null simulation."""

    n_donors_per_group: int
    cells_per_donor: int
    n_genes: int
    seed: int
    cell_nom_fp: int
    cell_fdr_fp: int
    pb_nom_fp: int
    pb_fdr_fp: int
    top_gene_idx: int
    top_gene_cell_p: float
    top_gene_cell_fdr: float
    top_gene_pb_p: float
    top_gene_pb_fdr: float
    cell_pvals: np.ndarray
    cell_fdr: np.ndarray
    pb_pvals: np.ndarray
    pb_fdr: np.ndarray


def simulate_null_cohort(
    n_donors_per_group: int = 3,
    cells_per_donor: int = 3000,
    n_genes: int = 500,
    donor_log_sd: float = 0.35,
    cell_dispersion: float = 0.40,
    seed: int = 20261215,
) -> SimulationSummary:
    """Simulate a null scRNA-seq cohort and evaluate cell-level vs. pseudobulk tests."""
    rng = np.random.default_rng(seed)
    n_donors = 2 * n_donors_per_group
    group_labels = np.array([0] * n_donors_per_group + [1] * n_donors_per_group)

    # Baseline gene means ~0.3 to 15 UMIs per cell (zero true treatment difference).
    gene_means = np.exp(rng.normal(loc=-0.3, scale=0.9, size=n_genes))
    gene_means = np.clip(gene_means, 0.15, 25.0)

    # Donor random effects (shared biology, processing, and host state within a biopsy).
    donor_effects = rng.normal(loc=0.0, scale=donor_log_sd, size=(n_donors, n_genes))
    donor_depth = np.exp(rng.normal(loc=0.0, scale=0.12, size=(n_donors, 1)))

    # Accumulate raw integer counts per cell for cell-level testing and per donor for pseudobulk.
    ctrl_cells = []
    trt_cells = []
    donor_pseudobulk = np.zeros((n_donors, n_genes), dtype=np.int64)

    gamma_shape = 1.0 / cell_dispersion
    for d in range(n_donors):
        cell_depth = np.exp(rng.normal(loc=0.0, scale=0.25, size=(cells_per_donor, 1)))
        expected_rate = (
            gene_means[None, :]
            * np.exp(donor_effects[d])[None, :]
            * donor_depth[d]
            * cell_depth
        )
        # Poisson-Gamma (Negative Binomial) count generation across cells in donor d.
        gamma_noise = rng.gamma(
            shape=gamma_shape, scale=cell_dispersion, size=(cells_per_donor, n_genes)
        )
        counts = rng.poisson(expected_rate * gamma_noise).astype(np.int32)
        donor_pseudobulk[d] = counts.sum(axis=0, dtype=np.int64)

        # Log-normalize counts per 10,000 UMIs (standard Seurat/Scanpy cell-level input).
        cell_totals = np.maximum(counts.sum(axis=1, keepdims=True), 1)
        norm_counts = np.log1p(counts / cell_totals * 10000.0)
        if group_labels[d] == 0:
            ctrl_cells.append(norm_counts)
        else:
            trt_cells.append(norm_counts)

    ctrl_mat = np.vstack(ctrl_cells)
    trt_mat = np.vstack(trt_cells)

    # 1. Naive cell-level test (pools correlated cells from all donors in each group).
    mw_res = stats.mannwhitneyu(
        trt_mat, ctrl_mat, axis=0, alternative="two-sided", method="asymptotic"
    )
    cell_pvals = np.clip(np.asarray(mw_res.pvalue, dtype=np.float64), 1e-300, 1.0)
    cell_fdr = stats.false_discovery_control(cell_pvals, method="bh")

    # 2. Donor pseudobulk test (sums raw integer counts per donor -> log2-CPM -> Welch t-test).
    donor_totals = donor_pseudobulk.sum(axis=1, keepdims=True)
    log2_cpm = np.log2(donor_pseudobulk / donor_totals * 1_000_000.0 + 1.0)
    pb_ctrl = log2_cpm[group_labels == 0]
    pb_trt = log2_cpm[group_labels == 1]
    t_res = stats.ttest_ind(pb_trt, pb_ctrl, axis=0, equal_var=False)
    pb_pvals = np.nan_to_num(np.asarray(t_res.pvalue, dtype=np.float64), nan=1.0)
    pb_fdr = stats.false_discovery_control(pb_pvals, method="bh")

    top_idx = int(np.argmin(cell_pvals))
    return SimulationSummary(
        n_donors_per_group=n_donors_per_group,
        cells_per_donor=cells_per_donor,
        n_genes=n_genes,
        seed=seed,
        cell_nom_fp=int(np.sum(cell_pvals < 0.05)),
        cell_fdr_fp=int(np.sum(cell_fdr < 0.05)),
        pb_nom_fp=int(np.sum(pb_pvals < 0.05)),
        pb_fdr_fp=int(np.sum(pb_fdr < 0.05)),
        top_gene_idx=top_idx,
        top_gene_cell_p=float(cell_pvals[top_idx]),
        top_gene_cell_fdr=float(cell_fdr[top_idx]),
        top_gene_pb_p=float(pb_pvals[top_idx]),
        top_gene_pb_fdr=float(pb_fdr[top_idx]),
        cell_pvals=cell_pvals,
        cell_fdr=cell_fdr,
        pb_pvals=pb_pvals,
        pb_fdr=pb_fdr,
    )


def save_comparison_plot(summary: SimulationSummary, output_path: str) -> None:
    """Save a two-panel diagnostic plot comparing false-positive inflation."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.facecolor": "#FAF9F5",
            "axes.facecolor": "#F4F2EC",
            "axes.edgecolor": "#0B2545",
            "axes.labelcolor": "#0B2545",
            "xtick.color": "#0B2545",
            "ytick.color": "#0B2545",
            "text.color": "#0B2545",
            "font.size": 10,
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=180)
    fig.subplots_adjust(top=0.80, bottom=0.16, left=0.07, right=0.97, wspace=0.28)

    # Panel A: False-positive counts under the true null.
    labels = ["Nominal p < 0.05", "BH FDR < 0.05"]
    x = np.arange(len(labels))
    width = 0.34
    cell_vals = [
        100.0 * summary.cell_nom_fp / summary.n_genes,
        100.0 * summary.cell_fdr_fp / summary.n_genes,
    ]
    pb_vals = [
        100.0 * summary.pb_nom_fp / summary.n_genes,
        100.0 * summary.pb_fdr_fp / summary.n_genes,
    ]

    bars_cell = ax1.bar(
        x - width / 2, cell_vals, width, label="Cell-level pooled (n = 18,000)", color="#B91C1C", zorder=3
    )
    bars_pb = ax1.bar(
        x + width / 2, pb_vals, width, label="Donor pseudobulk (n = 6)", color="#0369A1", zorder=3
    )
    ax1.axhline(5.0, color="#0B2545", linestyle="--", linewidth=1.1, label="Expected 5% nominal null", zorder=2)
    ax1.set_xticks(x, labels)
    ax1.set_ylabel("False-positive genes (%)")
    ax1.set_ylim(0, 128.0)
    ax1.set_title("A. Null false-positive rate (true diff = 0)", fontsize=11, fontweight="bold")
    ax1.legend(frameon=True, facecolor="#F4F2EC", edgecolor="none", fontsize=8.3, loc="upper right")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    for bar in list(bars_cell) + list(bars_pb):
        h = bar.get_height()
        y_pos = h + 1.8 if h > 0 else 6.5
        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            y_pos,
            f"{h:.1f}%",
            ha="center",
            va="bottom",
            fontsize=8.5,
            fontweight="bold",
            zorder=5,
        )

    # Panel B: -log10(p) distribution mismatch.
    cell_mlog10 = np.clip(-np.log10(summary.cell_pvals), 0.0, 60.0)
    pb_mlog10 = -np.log10(np.clip(summary.pb_pvals, 1e-12, 1.0))
    ax2.scatter(
        pb_mlog10,
        cell_mlog10,
        s=18,
        alpha=0.65,
        color="#64748B",
        edgecolors="none",
        label="Null genes (n = 500)",
    )
    top_x = pb_mlog10[summary.top_gene_idx]
    top_y = cell_mlog10[summary.top_gene_idx]
    ax2.scatter([top_x], [top_y], s=55, color="#B91C1C", zorder=5, label=f"Gene_{summary.top_gene_idx:03d}")
    ax2.axhline(-np.log10(0.05), color="#B91C1C", linestyle=":", linewidth=1.0)
    ax2.axvline(-np.log10(0.05), color="#0369A1", linestyle=":", linewidth=1.0)
    ax2.set_xlabel("Donor pseudobulk -log10(p)")
    ax2.set_ylabel("Cell-level pooled -log10(p) [capped at 60]")
    ax2.set_title("B. Per-gene p-value inflation under null", fontsize=11, fontweight="bold")
    ax2.legend(frameon=True, facecolor="#F4F2EC", edgecolor="none", fontsize=8.3, loc="center right")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle(
        "Illustrative Synthetic Null Simulation: 6 Donors (18,000 Cells) With Zero Treatment Effect",
        fontsize=12.5,
        fontweight="bold",
        y=0.95,
    )
    fig.text(
        0.5,
        0.02,
        f"CodingGenes starter demo | seed={summary.seed} | {summary.n_donors_per_group} vs. "
        f"{summary.n_donors_per_group} donors, {summary.cells_per_donor} cells/donor, {summary.n_genes} genes",
        ha="center",
        fontsize=8.5,
        color="#475569",
    )
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=str, default=None, help="Optional PNG output path.")
    parser.add_argument("--seed", type=int, default=20261215, help="Random seed.")
    args = parser.parse_args()

    s = simulate_null_cohort(seed=args.seed)
    total_cells = 2 * s.n_donors_per_group * s.cells_per_donor
    print("=== Illustrative Synthetic Null Simulation (Zero True Treatment Effect) ===")
    print(
        f"Cohort: {2 * s.n_donors_per_group} donors ({s.n_donors_per_group} Control vs. "
        f"{s.n_donors_per_group} Treated), {s.cells_per_donor} cells/donor "
        f"({total_cells:,} total cells), {s.n_genes} genes, seed={s.seed}"
    )
    print(
        f"Naive cell-level Mann-Whitney (n = {total_cells:,} cells): "
        f"{s.cell_nom_fp}/{s.n_genes} ({100.0 * s.cell_nom_fp / s.n_genes:.1f}%) at p < 0.05 | "
        f"{s.cell_fdr_fp}/{s.n_genes} ({100.0 * s.cell_fdr_fp / s.n_genes:.1f}%) at BH FDR < 0.05"
    )
    print(
        f"Donor pseudobulk Welch t-test (n = {2 * s.n_donors_per_group} donors): "
        f"{s.pb_nom_fp}/{s.n_genes} ({100.0 * s.pb_nom_fp / s.n_genes:.1f}%) at p < 0.05 | "
        f"{s.pb_fdr_fp}/{s.n_genes} ({100.0 * s.pb_fdr_fp / s.n_genes:.1f}%) at BH FDR < 0.05"
    )
    print(
        f"Example null false positive (Gene_{s.top_gene_idx:03d}): "
        f"cell-level p = {s.top_gene_cell_p:.3e} (FDR = {s.top_gene_cell_fdr:.3e}) vs. "
        f"donor pseudobulk p = {s.top_gene_pb_p:.4f} (FDR = {s.top_gene_pb_fdr:.4f})"
    )

    if args.plot:
        save_comparison_plot(s, args.plot)
        print(f"Saved diagnostic figure to: {args.plot}")


if __name__ == "__main__":
    main()
