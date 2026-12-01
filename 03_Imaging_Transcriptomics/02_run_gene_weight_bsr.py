"""Compute PLS1 gene-weight bootstrap ratios by resampling homologous parcels."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


DEFAULT_GROUPS = ("AD", "MDD")
EPS = np.finfo(float).eps


@dataclass(frozen=True)
class Inputs:
    expression: pd.DataFrame
    z_values: pd.DataFrame
    cluster_matrix: np.ndarray
    cluster_membership: pd.DataFrame


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    values = np.asarray(p_values, dtype=float)
    if values.ndim != 1 or not np.isfinite(values).all():
        raise ValueError("BH input must be a finite one-dimensional array")
    order = np.argsort(values)
    ranked = values[order]
    scale = len(values) / np.arange(1, len(values) + 1)
    adjusted_ranked = np.minimum.accumulate((ranked * scale)[::-1])[::-1]
    adjusted = np.empty_like(values)
    adjusted[order] = np.clip(adjusted_ranked, 0, 1)
    return adjusted


def homolog_key(label: str) -> str:
    if label.startswith(("L_", "R_")):
        return label[2:]
    raise ValueError(f"Unexpected HCP-MMP label without hemisphere prefix: {label}")


def load_inputs(data_dir: Path, groups: tuple[str, ...]) -> Inputs:
    expression = pd.read_csv(
        data_dir / "expression.csv", index_col=0
    )
    z_values = pd.read_csv(
        data_dir / "regional_maps.csv", index_col=0
    )
    atlas_info = pd.read_csv(
        data_dir / "parcel_labels.csv"
    ).set_index("id")

    expression.index = expression.index.astype(int)
    z_values.index = z_values.index.astype(int)
    atlas_info.index = atlas_info.index.astype(int)
    if not (
        expression.index.is_unique
        and z_values.index.is_unique
        and atlas_info.index.is_unique
    ):
        raise ValueError("Parcel IDs must be unique in each input table")
    if not expression.index.equals(z_values.index):
        raise ValueError("Expression and disease-map rows are not aligned")
    if any(group not in z_values for group in groups):
        raise ValueError(f"Missing selected response groups: {groups}")
    z_values = z_values.loc[:, list(groups)]
    if expression.shape[0] < 4 or expression.shape[1] < 2:
        raise ValueError("At least four parcels and two genes are required")
    if not expression.columns.is_unique:
        raise ValueError("Gene identifiers must be unique")
    if not np.isfinite(expression.to_numpy(float)).all():
        raise ValueError("Expression matrix contains non-finite values")
    if not np.isfinite(z_values.to_numpy(float)).all():
        raise ValueError("Disease maps contain non-finite values")

    included_info = atlas_info.loc[expression.index].copy()
    included_info["cluster_key"] = included_info["label"].map(homolog_key)
    grouped = list(included_info.groupby("cluster_key", sort=True))
    if any(len(group) > 2 for _, group in grouped):
        raise ValueError("A homologous cluster contains more than two parcels")

    region_position = {
        int(region_id): position
        for position, region_id in enumerate(expression.index)
    }
    cluster_matrix = np.zeros((len(grouped), len(expression)), dtype=float)
    membership_rows: list[dict[str, object]] = []
    for cluster_index, (cluster_key, group) in enumerate(grouped):
        for region_id, row in group.iterrows():
            cluster_matrix[cluster_index, region_position[int(region_id)]] = 1.0
            membership_rows.append(
                {
                    "cluster_index": cluster_index + 1,
                    "cluster_key": cluster_key,
                    "cluster_size": len(group),
                    "region_id": int(region_id),
                    "region_label": row["label"],
                    "hemisphere": row["hemisphere"],
                }
            )
    membership = pd.DataFrame(membership_rows)
    cluster_sizes = cluster_matrix.sum(axis=1)
    if len(grouped) < 2 or not np.isin(cluster_sizes, [1, 2]).all():
        raise ValueError("Require at least two clusters, each with one or two parcels")
    for cluster_key, group in grouped:
        expected_hemispheres = group["label"].str[:1].tolist()
        if group["hemisphere"].tolist() != expected_hemispheres:
            raise ValueError(f"Hemisphere labels disagree in cluster {cluster_key}")
        if len(group) == 2 and set(expected_hemispheres) != {"L", "R"}:
            raise ValueError(f"A paired cluster must contain one L and one R parcel: {cluster_key}")
    return Inputs(
        expression=expression,
        z_values=z_values,
        cluster_matrix=cluster_matrix,
        cluster_membership=membership,
    )


def one_component_weight_from_moments(
    row_weights: np.ndarray,
    X: np.ndarray,
    X_squared: np.ndarray,
    y: np.ndarray,
    X_times_y: np.ndarray,
) -> np.ndarray:
    """Return oriented PLS1 weights for one or more weighted row samples."""
    sample_sizes = row_weights.sum(axis=1)
    sum_x = row_weights @ X
    sum_x_squared = row_weights @ X_squared
    sum_y = row_weights @ y
    sum_xy = row_weights @ X_times_y
    ss_x = np.maximum(
        sum_x_squared - sum_x * sum_x / sample_sizes[:, None], 0
    )
    covariance_scaled_x = (
        sum_xy - sum_x * sum_y[:, None] / sample_sizes[:, None]
    ) / np.sqrt(np.where(ss_x > EPS, ss_x, 1.0))
    norms = np.linalg.norm(covariance_scaled_x, axis=1, keepdims=True)
    if np.any(norms <= EPS):
        raise RuntimeError("Degenerate PLS1 bootstrap solution")
    return covariance_scaled_x / norms


def frozen_weight(path: Path, genes: pd.Index) -> np.ndarray:
    frame = pd.read_csv(path, index_col=0)
    if not frame.index.equals(genes):
        raise ValueError(f"Frozen weights in {path.name} do not match expression genes")
    return frame["PLS1"].to_numpy(float)


def validate_frozen_weight(
    X: np.ndarray, y: np.ndarray, frozen: np.ndarray, disease: str
) -> float:
    X_centered = X - X.mean(axis=0)
    X_sd = X.std(axis=0, ddof=0)
    y_z = (y - y.mean()) / y.std(ddof=0)
    cross = (X_centered / np.where(X_sd > EPS, X_sd, 1.0)).T @ y_z
    recalculated = cross / np.linalg.norm(cross)
    maximum_difference = float(np.max(np.abs(recalculated - frozen)))
    if maximum_difference > 1e-10:
        raise ValueError(
            f"Recalculated {disease} PLS1 weights do not reproduce the frozen "
            f"solution (max difference {maximum_difference:.3g})"
        )
    return maximum_difference


def cluster_bootstrap(
    inputs: Inputs,
    disease: str,
    original: np.ndarray,
    n_bootstrap: int,
    seed: int,
    batch_size: int,
    q_threshold: float,
) -> tuple[pd.DataFrame, dict[str, object]]:
    X = inputs.expression.to_numpy(float)
    X_squared = X * X
    y = inputs.z_values[disease].to_numpy(float)
    X_times_y = X * y[:, None]
    reproduction_error = validate_frozen_weight(X, y, original, disease)

    rng = np.random.default_rng(seed)
    n_clusters = inputs.cluster_matrix.shape[0]
    cluster_probability = np.full(n_clusters, 1 / n_clusters)
    sum_weights = np.zeros(X.shape[1], dtype=float)
    sum_squared_weights = np.zeros(X.shape[1], dtype=float)
    sign_matches = np.zeros(X.shape[1], dtype=np.int64)
    cosines = np.empty(n_bootstrap, dtype=float)
    sample_sizes = np.empty(n_bootstrap, dtype=float)

    completed = 0
    while completed < n_bootstrap:
        count = min(batch_size, n_bootstrap - completed)
        cluster_counts = rng.multinomial(
            n_clusters, cluster_probability, size=count
        ).astype(float)
        row_weights = cluster_counts @ inputs.cluster_matrix
        weights = one_component_weight_from_moments(
            row_weights, X, X_squared, y, X_times_y
        )
        stop = completed + count
        sample_sizes[completed:stop] = row_weights.sum(axis=1)
        cosines[completed:stop] = weights @ original
        sum_weights += weights.sum(axis=0)
        sum_squared_weights += np.square(weights).sum(axis=0)
        sign_matches += np.count_nonzero(
            np.signbit(weights) == np.signbit(original)[None, :], axis=0
        )
        completed = stop
        if completed % 500 == 0 or completed == n_bootstrap:
            print(
                f"[{disease}] homolog-cluster bootstrap {completed}/{n_bootstrap}",
                flush=True,
            )

    bootstrap_mean = sum_weights / n_bootstrap
    variance = np.maximum(
        (
            sum_squared_weights
            - n_bootstrap * np.square(bootstrap_mean)
        )
        / (n_bootstrap - 1),
        0,
    )
    standard_error = np.sqrt(variance)
    bootstrap_ratio = np.divide(
        original,
        standard_error,
        out=np.full_like(original, np.nan),
        where=standard_error > EPS,
    )
    if not np.isfinite(bootstrap_ratio).all():
        raise RuntimeError(f"Non-finite {disease} bootstrap ratios")
    approximate_p = 2 * norm.sf(np.abs(bootstrap_ratio))
    q_bh = benjamini_hochberg(approximate_p)

    result = pd.DataFrame(
        {
            "group": disease,
            "gene_symbol": inputs.expression.columns,
            "PLS1_gene_weight": original,
            "bootstrap_mean_weight": bootstrap_mean,
            "bootstrap_SE": standard_error,
            "bootstrap_ratio_BSR": bootstrap_ratio,
            "approximate_two_sided_normal_p": approximate_p,
            "q_BH_within_disorder": q_bh,
            "q_BH_lt_threshold": q_bh < q_threshold,
            "bootstrap_sign_stability": sign_matches / n_bootstrap,
            "approximate_normal_95CI_low": original - 1.96 * standard_error,
            "approximate_normal_95CI_high": original + 1.96 * standard_error,
        }
    ).sort_values("bootstrap_ratio_BSR", ascending=False, ignore_index=True)

    significant = result["q_BH_lt_threshold"]
    diagnostics: dict[str, object] = {
        "group": disease,
        "n_regions_observed": len(X),
        "n_homolog_clusters": n_clusters,
        "n_paired_clusters": int(
            np.count_nonzero(inputs.cluster_matrix.sum(axis=1) == 2)
        ),
        "n_singleton_clusters": int(
            np.count_nonzero(inputs.cluster_matrix.sum(axis=1) == 1)
        ),
        "n_genes": X.shape[1],
        "n_bootstrap": n_bootstrap,
        "seed": seed,
        "maximum_frozen_weight_reproduction_error": reproduction_error,
        "bootstrap_sample_n_min": int(sample_sizes.min()),
        "bootstrap_sample_n_median": float(np.median(sample_sizes)),
        "bootstrap_sample_n_max": int(sample_sizes.max()),
        "weight_cosine_min": float(cosines.min()),
        "weight_cosine_01": float(np.quantile(cosines, 0.01)),
        "weight_cosine_median": float(np.median(cosines)),
        "weight_cosine_max": float(cosines.max()),
        "q_threshold": q_threshold,
        "n_q_significant": int(significant.sum()),
        "n_q_significant_positive": int(
            (significant & result["bootstrap_ratio_BSR"].gt(0)).sum()
        ),
        "n_q_significant_negative": int(
            (significant & result["bootstrap_ratio_BSR"].lt(0)).sum()
        ),
    }
    return result, diagnostics


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir", type=Path, required=True,
        help="Directory with expression.csv, regional_maps.csv and parcel_labels.csv",
    )
    parser.add_argument(
        "--weights-dir", type=Path, required=True,
        help="Directory with the matching group-specific PLS gene weight CSV files",
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="Directory for the BSR tables"
    )
    parser.add_argument("--n-bootstrap", type=int, default=5000)
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--seed", type=int, default=20260813)
    parser.add_argument("--q-threshold", type=float, default=0.005)
    parser.add_argument("--groups", nargs="+", default=list(DEFAULT_GROUPS))
    parser.add_argument("--n-components", type=int, default=10,
                        help="Component count in the preceding PLS output filenames")
    args = parser.parse_args()
    if args.n_components < 1:
        parser.error("--n-components must be positive")
    if len(set(args.groups)) != len(args.groups) or any(
        not group.isidentifier() for group in args.groups
    ):
        parser.error("Groups must be unique identifier strings")
    if args.n_bootstrap < 2:
        parser.error("--n-bootstrap must be at least 2")
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    if not 0 < args.q_threshold < 1:
        parser.error("--q-threshold must be between 0 and 1")
    return args


def main() -> None:
    args = parse_args()
    inputs = load_inputs(args.data_dir, tuple(args.groups))
    results = []
    diagnostics = []
    for disease_index, disease in enumerate(args.groups):
        original = frozen_weight(
            args.weights_dir / f"{disease}_paired_PLS{args.n_components}_gene_weights.csv",
            inputs.expression.columns,
        )
        result, diagnostic = cluster_bootstrap(
            inputs,
            disease,
            original,
            args.n_bootstrap,
            args.seed + disease_index,
            args.batch_size,
            args.q_threshold,
        )
        results.append(result)
        diagnostics.append(diagnostic)

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(results, ignore_index=True).to_csv(
        output_dir / "Source_Data_all_gene_BSR.csv", index=False
    )
    pd.DataFrame(diagnostics).to_csv(
        output_dir / "bootstrap_diagnostics.csv", index=False
    )
    inputs.cluster_membership.to_csv(
        output_dir / "homolog_cluster_membership.csv", index=False
    )
    print(f"Completed BSR tables: {output_dir}", flush=True)


if __name__ == "__main__":
    main()
