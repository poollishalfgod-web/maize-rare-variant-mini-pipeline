#!/usr/bin/env Rscript
# 04_plot_results.R
# 使用 ggplot2 绘制 SFS 频率分布图、GWAS vs Burden 对比曼哈顿图与 QQ 图

suppressPackageStartupMessages(library(ggplot2))

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# 1. SFS 频率分布图
sfs <- read.csv("results/sfs_bins.csv", stringsAsFactors = FALSE)
sfs$maf_bin <- factor(sfs$maf_bin, levels = sfs$maf_bin)
sfs$category <- ifelse(seq_len(nrow(sfs)) <= 4, "Rare (MAF < 0.05)", "Common (MAF >= 0.05)")

p_sfs <- ggplot(sfs, aes(x = maf_bin, y = proportion * 100, fill = category)) +
  geom_col(width = 0.75, color = "white") +
  geom_text(aes(label = sprintf("%.1f%%", proportion * 100)), vjust = -0.4, size = 3.2) +
  scale_fill_manual(values = c("Rare (MAF < 0.05)" = "#D95F02", "Common (MAF >= 0.05)" = "#386CB0")) +
  labs(
    title = "Site Frequency Spectrum (SFS) of Simulated Maize Population",
    subtitle = "Rare variants (MAF < 0.05) dominate the variant spectrum (~79%)",
    x = "Minor Allele Frequency (MAF) Bin",
    y = "Proportion of Variants (%)",
    fill = "Variant Class"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "top",
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ylim(0, max(sfs$proportion * 100) * 1.15)

ggsave("figures/01_sfs_distribution.png", plot = p_sfs, width = 8.5, height = 5, dpi = 300)

# 2. 单变异 GWAS vs 基因水平 Burden 对比曼哈顿图
gwas <- read.csv("results/gwas_single_variant.csv", stringsAsFactors = FALSE)
burden <- read.csv("results/burden_gene_level.csv", stringsAsFactors = FALSE)

gwas_causal <- toupper(as.character(gwas$is_causal_rare_gene)) == "TRUE"
gwas_common <- toupper(as.character(gwas$is_common_control)) == "TRUE"
burden_causal <- toupper(as.character(burden$is_causal_rare_gene)) == "TRUE"

gwas_label <- sprintf("Single-Variant GWAS (N = %d SNPs)", nrow(gwas))
burden_label <- sprintf("Gene-Level Burden Test (N = %d Genes)", nrow(burden))

gwas_plot_df <- data.frame(
  pos_mb = gwas$pos / 1e6,
  neg_log10_p = gwas$neg_log10_p,
  method = gwas_label,
  group = ifelse(gwas_causal, "Causal Rare Gene", ifelse(gwas_common, "Common Control", "Background")),
  label = ifelse(gwas_causal & gwas$p_bonf < 0.05, gwas$gene_id, ""),
  stringsAsFactors = FALSE
)

burden_plot_df <- data.frame(
  pos_mb = burden$mid_pos / 1e6,
  neg_log10_p = burden$neg_log10_p,
  method = burden_label,
  group = ifelse(burden_causal, "Causal Rare Gene", "Background"),
  label = ifelse(burden_causal & burden$p_bonf < 0.05, burden$gene_id, ""),
  stringsAsFactors = FALSE
)

manhattan_df <- rbind(gwas_plot_df, burden_plot_df)
manhattan_df$method <- factor(manhattan_df$method, levels = c(gwas_label, burden_label))
manhattan_df$group <- factor(manhattan_df$group, levels = c("Background", "Common Control", "Causal Rare Gene"))

thresh_df <- data.frame(
  method = factor(c(gwas_label, burden_label), levels = c(gwas_label, burden_label)),
  y_thresh = c(-log10(0.05 / nrow(gwas)), -log10(0.05 / nrow(burden)))
)

p_manhattan <- ggplot(manhattan_df, aes(x = pos_mb, y = neg_log10_p, color = group)) +
  geom_point(aes(size = group, alpha = group)) +
  geom_hline(data = thresh_df, aes(yintercept = y_thresh), linetype = "dashed", color = "#B2182B", linewidth = 0.6) +
  geom_text(
    data = subset(manhattan_df, label != ""),
    aes(label = label),
    vjust = -0.8,
    size = 3.2,
    fontface = "bold",
    show.legend = FALSE,
    check_overlap = TRUE
  ) +
  facet_wrap(~ method, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("Background" = "#999999", "Common Control" = "#2B83BA", "Causal Rare Gene" = "#D7191C")) +
  scale_size_manual(values = c("Background" = 1.2, "Common Control" = 2.4, "Causal Rare Gene" = 2.8)) +
  scale_alpha_manual(values = c("Background" = 0.55, "Common Control" = 0.95, "Causal Rare Gene" = 0.95)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(
    title = "Single-Variant GWAS vs. Gene-Level Burden Test",
    subtitle = "Red dashed lines indicate Bonferroni significance thresholds (alpha = 0.05)",
    x = "Simulated Genomic Position (Mb)",
    y = expression(-log[10](italic(P))),
    color = "Locus Type",
    size = "Locus Type",
    alpha = "Locus Type"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    strip.text = element_text(face = "bold", size = 11),
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave("figures/02_gwas_vs_burden_manhattan.png", plot = p_manhattan, width = 9.5, height = 7, dpi = 300)

# 3. 单变异 GWAS QQ 图（检验假阳性膨胀）
p_sorted <- sort(gwas$p_value)
qq_df <- data.frame(
  expected = -log10(ppoints(length(p_sorted))),
  observed = -log10(p_sorted)
)

p_qq <- ggplot(qq_df, aes(x = expected, y = observed)) +
  geom_point(color = "#386CB0", alpha = 0.7, size = 1.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#D7191C", linewidth = 0.7) +
  labs(
    title = "QQ Plot of Single-Variant GWAS P-values",
    subtitle = "Points follow the diagonal under null; upper tail reflects true causal signals",
    x = expression(Expected ~ -log[10](italic(P))),
    y = expression(Observed ~ -log[10](italic(P)))
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", color = NA))

ggsave("figures/03_gwas_qqplot.png", plot = p_qq, width = 6, height = 5.5, dpi = 300)

cat("[DONE] 已生成 3 张科研图表:\n")
cat("  - figures/01_sfs_distribution.png\n")
cat("  - figures/02_gwas_vs_burden_manhattan.png\n")
cat("  - figures/03_gwas_qqplot.png\n")
