#!/usr/bin/env python3
"""
01_maf_sfs_analysis.py
模拟贴近玉米群体的 0/1/2 基因型矩阵，计算 MAF（次等位基因频率）与 SFS（位点频率谱）。
"""

from pathlib import Path
import numpy as np
import pandas as pd


def simulate_maize_genotypes(
    n_samples: int = 1000,
    n_variants: int = 5000,
    rare_ratio: float = 0.79,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """模拟二倍体基因型矩阵 (n_samples x n_variants)，编码为 0/1/2。"""
    rng = np.random.default_rng(seed)

    n_rare = int(n_variants * rare_ratio)
    n_common = n_variants - n_rare

    rare_af = np.clip(rng.beta(0.5, 25.0, size=n_rare), 0.002, 0.045)
    common_af = rng.uniform(0.05, 0.50, size=n_common)

    true_af = np.concatenate([rare_af, common_af])
    rng.shuffle(true_af)

    geno = rng.binomial(n=2, p=true_af, size=(n_samples, n_variants)).astype(np.int8)
    return geno, true_af


def compute_maf(geno: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """0/1/2 编码下，每个样本有 2 个等位基因拷贝，因此分母为 2 * n_samples。"""
    n_samples = geno.shape[0]
    alt_af = geno.sum(axis=0) / (2.0 * n_samples)
    maf = np.minimum(alt_af, 1.0 - alt_af)
    return alt_af, maf


def main() -> None:
    results_dir = Path("results")
    results_dir.mkdir(parents=True, exist_ok=True)

    n_samples, n_variants = 1000, 5000
    geno, _ = simulate_maize_genotypes(n_samples=n_samples, n_variants=n_variants)
    alt_af, maf = compute_maf(geno)

    poly_mask = maf > 0
    geno, alt_af, maf = geno[:, poly_mask], alt_af[poly_mask], maf[poly_mask]
    is_rare = maf < 0.05

    n_poly = geno.shape[1]
    snp_ids = [f"chr1_snp_{i:05d}" for i in range(1, n_poly + 1)]

    maf_df = pd.DataFrame(
        {
            "snp_id": snp_ids,
            "alt_af": np.round(alt_af, 6),
            "maf": np.round(maf, 6),
            "category": np.where(is_rare, "Rare (<0.05)", "Common (>=0.05)"),
        }
    )
    maf_df.to_csv(results_dir / "maf_summary.csv", index=False)

    bins = [0.0, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.40, 0.5001]
    labels = [
        "(0, 0.005]", "(0.005, 0.01]", "(0.01, 0.02]", "(0.02, 0.05]",
        "(0.05, 0.10]", "(0.10, 0.20]", "(0.20, 0.30]", "(0.30, 0.40]", "(0.40, 0.50]",
    ]
    maf_df["maf_bin"] = pd.cut(maf_df["maf"], bins=bins, labels=labels, right=True)
    sfs_df = (
        maf_df.groupby("maf_bin", observed=False)
        .size()
        .reset_index(name="variant_count")
    )
    sfs_df["proportion"] = np.round(sfs_df["variant_count"] / n_poly, 6)
    sfs_df.to_csv(results_dir / "sfs_bins.csv", index=False)

    np.savez_compressed(
        results_dir / "genotypes.npz",
        geno=geno,
        snp_ids=np.array(snp_ids),
        maf=maf,
    )

    print(f"[DONE] 样本数: {n_samples}, 多态性位点数: {n_poly}")
    print(f"[INFO] 稀有变异 (MAF < 0.05) 占比: {is_rare.mean() * 100:.2f}%")
    print("[OUT]  results/maf_summary.csv, results/sfs_bins.csv, results/genotypes.npz")


if __name__ == "__main__":
    main()
