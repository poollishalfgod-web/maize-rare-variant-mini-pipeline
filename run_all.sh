#!/usr/bin/env bash
set -euo pipefail

# 优先使用项目虚拟环境中的 Python，即使未手动激活也能正常跑通
if [ -x ".venv/bin/python" ]; then
    PYTHON_BIN=".venv/bin/python"
else
    PYTHON_BIN="python3"
fi

echo "=========================================="
echo "[1/5] 模拟玉米群体基因型并计算 MAF / SFS..."
echo "=========================================="
"$PYTHON_BIN" scripts/01_maf_sfs_analysis.py

echo "=========================================="
echo "[2/5] 对比单变异 GWAS 与基因水平 Burden 检验..."
echo "=========================================="
"$PYTHON_BIN" scripts/02_gwas_vs_burden.py

echo "=========================================="
echo "[3/5] 分析玉米启动子调控基序与侧翼窗口..."
echo "=========================================="
"$PYTHON_BIN" scripts/03_seq_context.py

echo "=========================================="
echo "[4/5] 使用 R (ggplot2) 生成科研图表..."
echo "=========================================="
Rscript scripts/04_plot_results.R

echo "=========================================="
echo "[5/5] 训练纯 CPU 1D-CNN 自动发现植物 G-box 基序..."
echo "=========================================="
"$PYTHON_BIN" scripts/05_pytorch_motif_cnn.py

echo "=========================================="
echo "[ALL DONE] 5 步完整流程运行成功！结果在 results/，图表在 figures/"
echo "==========================================" 
