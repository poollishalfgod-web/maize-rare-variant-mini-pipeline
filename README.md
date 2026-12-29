# maize-rare-variant-mini-pipeline

面向玉米稀有变异聚合检验与调控区序列特征分析的轻量级可复现生信流程（纯 CPU 环境）。

## 项目结构
- \`scripts/01_maf_sfs_analysis.py\`：模拟玉米 0/1/2 基因型矩阵，计算 MAF 与位点频率谱（SFS）
- \`scripts/02_gwas_vs_burden.py\`：单变异 GWAS 线性回归 vs 基因水平 Burden 聚合检验对比
- \`scripts/03_seq_context.py\`：玉米开花期基因启动子序列下载、侧翼窗口提取与植物调控基序统计
- \`scripts/04_plot_results.R\`：基于 tidyverse/ggplot2 绘制 SFS、对比曼哈顿图与 QQ 图
- \`scripts/05_pytorch_motif_cnn.py\`：极简 1D-CNN 启动子基序二分类闭环
- \`run_all.sh\`：一键运行全流程

## 快速开始
（待流程跑通后补充）

## Limitations
（待补充方法局限性与模拟数据假设）
