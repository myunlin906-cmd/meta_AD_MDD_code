"""Fit parcel-level PLS and run response-label permutations on supplied inputs."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import linregress, rankdata
from sklearn.cross_decomposition import PLSRegression


N_COMPONENTS = 10
N_NULL = 10_000
SEED = 20260724
EPS = np.finfo(float).eps


def log(message: str) -> None:
    print(message, flush=True)


def zscore(a: np.ndarray, axis=0) -> np.ndarray:
    """Population-standardize an array while protecting constant columns."""
    values = np.asarray(a, float)
    mean = values.mean(axis=axis, keepdims=True)
    sd = values.std(axis=axis, ddof=0, keepdims=True)
    return (values - mean) / np.where(sd > EPS, sd, 1)


def fit_pls_metrics(X: np.ndarray, y: np.ndarray, ncomp: int):
    """Fit oriented PLS components and return locked component metrics."""
    Xz, yz = zscore(X, 0), zscore(y)
    model = PLSRegression(
        n_components=ncomp, scale=False, max_iter=1000, tol=1e-8
    ).fit(Xz, yz.reshape(-1, 1))
    scores = model.x_scores_.copy()
    weights = model.x_weights_.copy()
    covariance = np.asarray(
        [
            np.dot(scores[:, k] - scores[:, k].mean(), yz - yz.mean())
            / (len(yz) - 1)
            for k in range(ncomp)
        ]
    )
    signs = np.sign(covariance)
    signs[signs == 0] = 1
    scores *= signs
    weights *= signs
    covariance *= signs
    covariance_squared = covariance**2
    covariance_fraction = covariance_squared / (covariance_squared.sum() + EPS)
    y_loadings = model.y_loadings_.ravel()
    contribution = scores * (y_loadings * signs)[None, :]
    incremental_r2 = (contribution**2).sum(axis=0) / (np.sum(yz**2) + EPS)
    cumulative_r2 = np.cumsum(incremental_r2)
    return (
        model,
        scores,
        weights,
        covariance_squared,
        covariance_fraction,
        incremental_r2,
        cumulative_r2,
    )


def _empirical_p(obs: np.ndarray, null: np.ndarray):
    raw = (1 + (null >= obs[None, :]).sum(axis=0)) / (len(null) + 1)
    raw_scale_max_t = (
        1
        + (null.max(axis=1)[:, None] >= obs[None, :]).sum(axis=0)
    ) / (len(null) + 1)
    return raw, raw_scale_max_t


def disease_specific_component_p(obs: np.ndarray, null: np.ndarray) -> dict:
    """Compute raw, studentized maxT and permutation-minP component tests."""
    observed = np.asarray(obs, float)
    null_values = np.asarray(null, float)
    raw, raw_scale_max_t = _empirical_p(observed, null_values)

    null_mean = null_values.mean(axis=0)
    null_sd = null_values.std(axis=0, ddof=1)
    safe_sd = np.where(null_sd > EPS, null_sd, 1.0)
    observed_z = (observed - null_mean) / safe_sd
    null_z = (null_values - null_mean) / safe_sd
    studentized_max = null_z.max(axis=1)
    studentized_max_t = (
        1
        + (studentized_max[:, None] >= observed_z[None, :]).sum(axis=0)
    ) / (len(null_values) + 1)

    null_p = np.empty_like(null_values, dtype=float)
    for component in range(null_values.shape[1]):
        upper_tail_rank = rankdata(-null_values[:, component], method="max")
        null_p[:, component] = (1 + upper_tail_rank) / (len(null_values) + 1)
    null_min_p = null_p.min(axis=1)
    permutation_min_p = (
        1 + (null_min_p[:, None] <= raw[None, :]).sum(axis=0)
    ) / (len(null_values) + 1)

    return {
        "raw": raw,
        "raw_scale_maxT": raw_scale_max_t,
        "observed_studentized_z": observed_z,
        "studentized_maxT": studentized_max_t,
        "permutation_minP": permutation_min_p,
    }


def null_incremental_r2_kernel(X, surrogates, ncomp, label):
    """Exact univariate PLS incremental Y-R2 null in region-kernel space."""
    Xz = zscore(X, axis=0)
    base_kernel = Xz @ Xz.T
    result = np.empty((len(surrogates), ncomp), float)
    for i, y in enumerate(surrogates):
        original_y = zscore(y).ravel()
        residual_y = original_y.copy()
        kernel = base_kernel.copy()
        y_ss = max(float(original_y @ original_y), 1e-12)
        for k in range(ncomp):
            norm = np.sqrt(max(float(residual_y @ kernel @ residual_y), 1e-12))
            score = kernel @ residual_y / norm
            score_ss = max(float(score @ score), 1e-12)
            x_loading = kernel @ score / score_ss
            y_loading = float(residual_y @ score / score_ss)
            contribution = score * y_loading
            result[i, k] = float(contribution @ contribution) / y_ss
            kernel = (
                kernel
                - np.outer(score, x_loading)
                - np.outer(x_loading, score)
                + np.outer(score, score)
                * float(x_loading @ x_loading) / score_ss
            )
            residual_y = residual_y - contribution
        if (i + 1) % 500 == 0 or i + 1 == len(surrogates):
            log(f"[{label}] incremental R2 null {i + 1}/{len(surrogates)}")
    return result


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        required=True,
        help=(
            "Directory with expression.csv and "
            "regional_maps.csv"
        ),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory for PLS tables and null arrays",
    )
    parser.add_argument("--n-components", type=int, default=N_COMPONENTS)
    parser.add_argument("--n-null", type=int, default=N_NULL)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--groups", nargs="+", default=["AD", "MDD"])
    args = parser.parse_args()
    if len(set(args.groups)) != len(args.groups) or any(
        not group.isidentifier() for group in args.groups
    ):
        parser.error("Groups must be unique identifier strings")
    if args.n_components < 1:
        parser.error("--n-components must be positive")
    if args.n_null < 2:
        parser.error("--n-null must be at least 2")
    return args


def main() -> None:
    args = parse_args()
    data_dir = args.data_dir.resolve()
    output_dir = args.output_dir.resolve()

    expression = pd.read_csv(
        data_dir / "expression.csv", index_col=0
    )
    z_values = pd.read_csv(
        data_dir / "regional_maps.csv", index_col=0
    )
    if not expression.index.is_unique or not z_values.index.is_unique:
        raise ValueError("Expression and SDM-Z parcel IDs must be unique")
    if not expression.index.equals(z_values.index):
        raise ValueError("Expression and SDM-Z parcel IDs must match in order")

    if not expression.columns.is_unique:
        raise ValueError("Expression gene identifiers must be unique")
    if not 1 <= args.n_components <= min(len(expression) - 1, expression.shape[1]):
        raise ValueError("Component count exceeds the input dimensions")
    if not np.isfinite(expression.to_numpy(float)).all():
        raise ValueError("Expression values must be finite")
    if (expression.to_numpy(float).std(axis=0) <= EPS).any():
        raise ValueError("Remove constant gene columns before fitting")
    for group in args.groups:
        if group not in z_values:
            raise ValueError(f"Missing response group: {group}")
        y_check = z_values[group].to_numpy(float)
        if not np.isfinite(y_check).all() or y_check.std() <= EPS:
            raise ValueError(f"Response group must be finite and variable: {group}")

    output_dir.mkdir(parents=True, exist_ok=True)
    X = expression.to_numpy(float)
    rng = np.random.default_rng(args.seed)
    stem = f"paired_PLS{args.n_components}"
    columns = [f"PLS{k}" for k in range(1, args.n_components + 1)]
    component_rows = []
    association_rows = []

    for disease in args.groups:
        y = z_values[disease].to_numpy(float)
        log(f"[{disease}] fitting {args.n_components} components")
        _, scores, weights, cov2, fraction, incr2, cumulative = fit_pls_metrics(
            X, y, args.n_components
        )
        surrogates = np.asarray(
            [rng.permutation(y) for _ in range(args.n_null)], float
        )
        null_r2 = null_incremental_r2_kernel(
            X, surrogates, args.n_components, f"{disease}-PLS-IID"
        )
        p = disease_specific_component_p(incr2, null_r2)
        pd.DataFrame(
            scores, index=expression.index, columns=columns
        ).to_csv(output_dir / f"{disease}_{stem}_region_scores.csv")
        pd.DataFrame(
            weights, index=expression.columns, columns=columns
        ).to_csv(output_dir / f"{disease}_{stem}_gene_weights.csv")
        np.save(output_dir / f"{disease}_{stem}_iid_R2_null.npy", null_r2)

        association = linregress(y, scores[:, 0])
        association_rows.append({
            "group": disease,
            "n_regions": len(y),
            "pearson_r": association.rvalue,
            # Permutation p value for the PLS1 incremental R² test.
            "permutation_p_raw": p["raw"][0],
            "slope": association.slope,
            "intercept": association.intercept,
        })
        for k in range(args.n_components):
            component_rows.append({
                "group": disease,
                "component": k + 1,
                "incremental_y_r2": incr2[k],
                "cumulative_y_r2": cumulative[k],
                "squared_covariance": cov2[k],
                f"covariance_fraction_among_{args.n_components}": fraction[k],
                "iid_random_R2_p_raw": p["raw"][k],
                f"iid_random_R2_p_maxT_within_{args.n_components}": p["studentized_maxT"][k],
                f"iid_random_R2_p_minP_within_{args.n_components}": p["permutation_minP"][k],
            })

    pd.DataFrame(component_rows).to_csv(
        output_dir / f"parcel_{stem}_results.csv", index=False
    )
    pd.DataFrame(association_rows).to_csv(
        output_dir / "PLS1_association_statistics.csv", index=False
    )
    log(f"Completed PLS tables: {output_dir}")


if __name__ == "__main__":
    main()
