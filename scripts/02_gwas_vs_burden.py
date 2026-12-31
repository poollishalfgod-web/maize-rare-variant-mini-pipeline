#!/usr/bin/env python3
"""
02_gwas_vs_burden.py
对比单变异 GWAS（OLS）与基因水平 Burden 稀有变异聚合检验，演示多重检验校正下的统计功效差异。
"""

from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests


def assign_genes(n_variants: int, gene_size: int = 25) -> tuple[np.ndarray, np.ndarray]:
    """将连续变异按固定窗口划归到模拟玉米基因中，并生成模拟物理位置 (bp)。"""
    gene_idx = np.arange(n_variants) // gene_size
    gene_ids = np.array([f"ZmGene_{i + 1:03d}" for i in gene_idx])
    positions = np.arange(1, n_variants + 1) * 2000
    return gene_ids, positions


def simulate_flowering_trait(
    geno: np.ndarray,
    maf: np.ndarray,
    gene_ids: np.ndarray,
    seed: int = 2026,
) -> tuple[np.ndarray, list[str], str]:
    """
    模拟玉米开花期数量性状表型：
    - 3 个因果基因携带同向中等效应的稀有变异 (MAF < 0.05)
    - 1 个常见变异因果基因作为单变异 GWAS 的阳性对照
    """
    rng = np.random.default_rng(seed)
    n_samples = geno.shape[0]
    y = rng.normal(loc=65.0, scale=1.0, size=n_samples)

    causal_rare_genes = ["ZmGene_040", "ZmGene_110", "ZmGene_165"]
    for g in causal_rare_genes:
        mask = (gene_ids == g) & (maf < 0.05)
        if mask.any():
            y += geno[:, mask].sum(axis=1) * 0.45

    common_control_gene = "ZmGene_080"
    common_idx = np.where((gene_ids == common_control_gene) & (maf >= 0.20))[0]
    if len(common_idx) > 0:
        y += geno[:, common_idx[0]] * 0.35

    return y, causal_rare_genes, common_control_gene


def run_ols(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """使用 statsmodels OLS 拟合单变量线性回归，返回 (beta, se, p_value)。"""
    if np.std(x) == 0:
        return 0.0, np.nan, 1.0
    X = sm.add_constant(x)
    model = sm.OLS(y, X).fit()
    beta = float(model.params[1])
    se = float(model.bse[1])
    pval = float(model.pvalues[1])
    return beta, se, max(pval, 1e-300)


def main() -> None:
    results_dir = Path("results")
    data = np.load(results_dir / "genotypes.npz", allow_pickle=True)
    geno = data["geno"]
    snp_ids = data["snp_ids"]
    maf = data["maf"]

    n_samples, n_variants = geno.shape
    gene_ids, positions = assign_genes(n_variants, gene_size=25)
    y, causal_rare_genes, common_control_gene = simulate_flowering_trait(
        geno, maf, gene_ids
    )
    causal_set = set(causal_rare_genes)

    # 1. 单变异 GWAS（逐个 SNP 跑 OLS）
    gwas_rows = []
    for j in range(n_variants):
        beta, se, pval = run_ols(geno[:, j], y)
        gwas_rows.append(
            {
                "snp_id": str(snp_ids[j]),
                "gene_id": str(gene_ids[j]),
                "pos": int(positions[j]),
                "maf": round(float(maf[j]), 6),
                "beta": round(beta, 5),
                "se": round(se, 5) if not np.isnan(se) else np.nan,
                "p_value": pval,
                "neg_log10_p": round(float(-np.log10(pval)), 4),
                "is_causal_rare_gene": str(gene_ids[j]) in causal_set,
                "is_common_control": str(gene_ids[j]) == common_control_gene,
            }
        )

    gwas_df = pd.DataFrame(gwas_rows)
    _, gwas_df["p_bonf"], _, _ = multipletests(gwas_df["p_value"], method="bonferroni")
    _, gwas_df["p_fdr"], _, _ = multipletests(gwas_df["p_value"], method="fdr_bh")
    gwas_df.to_csv(results_dir / "gwas_single_variant.csv", index=False)

    # 2. 基因水平 Burden 聚合检验（按基因累加所有 MAF < 0.05 的稀有变异拷贝数）
    burden_rows = []
    unique_genes = pd.unique(gene_ids)
    for g in unique_genes:
        gene_mask = gene_ids == g
        rare_mask = gene_mask & (maf < 0.05)
        mid_pos = int(np.median(positions[gene_mask]))
        n_rare = int(rare_mask.sum())

        if n_rare == 0:
            beta, se, pval, carriers = 0.0, np.nan, 1.0, 0
        else:
            burden_score = geno[:, rare_mask].sum(axis=1)
            carriers = int((burden_score > 0).sum())
            beta, se, pval = run_ols(burden_score, y)

        burden_rows.append(
            {
                "gene_id": str(g),
                "mid_pos": mid_pos,
                "n_rare_variants": n_rare,
                "rare_carriers": carriers,
                "beta": round(beta, 5),
                "se": round(se, 5) if not np.isnan(se) else np.nan,
                "p_value": pval,
                "neg_log10_p": round(float(-np.log10(pval)), 4),
                "is_causal_rare_gene": str(g) in causal_set,
            }
        )

    burden_df = pd.DataFrame(burden_rows)
    _, burden_df["p_bonf"], _, _ = multipletests(burden_df["p_value"], method="bonferroni")
    _, burden_df["p_fdr"], _, _ = multipletests(burden_df["p_value"], method="fdr_bh")
    burden_df.to_csv(results_dir / "burden_gene_level.csv", index=False)

    # 3. 打印对比摘要
    gwas_sig = gwas_df[gwas_df["p_bonf"] < 0.05]
    gwas_caught_rare_genes = sorted(
        set(gwas_sig.loc[gwas_sig["is_causal_rare_gene"], "gene_id"])
    )
    burden_sig = burden_df[burden_df["p_bonf"] < 0.05]
    burden_caught_rare_genes = sorted(
        set(burden_sig.loc[burden_sig["is_causal_rare_gene"], "gene_id"])
    )

    print(f"[DONE] 样本数: {n_samples}, 位点数: {n_variants}, 基因数: {len(unique_genes)}")
    print(f"[INFO] 真实稀有变异因果基因: {causal_rare_genes}")
    print(f"[GWAS]   Bonferroni 显著位点数: {len(gwas_sig)} | 检出的稀有因果基因: {gwas_caught_rare_genes}")
    print(f"[BURDEN] Bonferroni 显著基因数: {len(burden_sig)} | 检出的稀有因果基因: {burden_caught_rare_genes}")
    print("[OUT]  results/gwas_single_variant.csv, results/burden_gene_level.csv")


if __name__ == "__main__":
    main()
