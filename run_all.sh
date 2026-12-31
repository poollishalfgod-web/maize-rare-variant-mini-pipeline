#!/usr/bin/env bash
set -euo pipefail

# 优先使用项目虚拟环境中的 Python，即使未手动激活也能正常跑通
if [ -x ".venv/bin/python" ]; then
    PYTHON_BIN=".venv/bin/python"
else
    PYTHON_BIN="python3"
fi

echo "=========================================="
echo "[1/4] 模拟玉米群体基因型并计算 MAF / SFS..."
echo "=========================================="
"$PYTHON_BIN" scripts/01_maf_sfs_analysis.py

echo "=========================================="
echo "[2/4] 对比单变异 GWAS 与基因水平 Burden 检验..."
echo "=========================================="
"$PYTHON_BIN" scripts/02_gwas_vs_burden.py

echo "=========================================="
echo "[3/4] 分析玉米启动子调控基序与侧翼窗口..."
echo "=========================================="
"$PYTHON_BIN" scripts/03_seq_context.py

echo "=========================================="
echo "[4/4] 使用 R (ggplot2) 生成科研图表..."
echo "=========================================="
Rscript scripts/04_plot_results.R

echo "=========================================="
echo "[ALL DONE] 完整流程运行成功！结果在 results/，图表在 figures/"
echo "==========================================" 
