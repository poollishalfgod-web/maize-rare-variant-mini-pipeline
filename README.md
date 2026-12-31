# Maize Rare Variant Mini-Pipeline

面向玉米群体遗传与调控区序列分析的轻量级可复现生信流程（Python + R + Bash）。本项目在纯 CPU 环境下串联模拟群体基因型分析、单变异 GWAS 与基因水平 Burden 聚合检验功效对比、启动子顺式调控基序提取以及科研可视化，用于演示稀有变异分析的核心统计与工程逻辑。

## 核心模块与流程

| 步骤 | 脚本 | 核心功能 | 主要产出 |
| :--- | :--- | :--- | :--- |
| 1 | `scripts/01_maf_sfs_analysis.py` | 模拟 1,000 份玉米 0/1/2 基因型矩阵，计算 MAF 与 SFS 分箱 | `results/sfs_bins.csv`, `results/genotypes.npz` |
| 2 | `scripts/02_gwas_vs_burden.py` | 对比单变异 OLS GWAS 与基因水平 Burden 聚合检验（含 Bonferroni / FDR 校正） | `results/gwas_single_variant.csv`, `results/burden_gene_level.csv` |
| 3 | `scripts/03_seq_context.py` | 解析玉米启动子 2 kb FASTA，统计 GC 含量、植物基序并提取侧翼 +-100 bp 窗口 | `results/promoter_motif_summary.csv`, `results/promoter_flanking_windows.fasta` |
| 4 | `scripts/04_plot_results.R` | 使用 R `ggplot2` 绘制 SFS、对比曼哈顿图与 QQ 图 | `figures/01_sfs_distribution.png` 等 3 张图表 |
| 一键运行 | `run_all.sh` | 自动串联全部 Python 与 R 脚本，支持一键端到端复现 | 全部结果表与科研图表 |

## 核心结果展示

### 1. 位点频率谱（SFS）分布
模拟群体中稀有变异（MAF < 0.05）占绝大多数（约 75%–79%），呈现典型的左高右低 L 型分布特征。

![Site Frequency Spectrum](figures/01_sfs_distribution.png)

### 2. 单变异 GWAS vs. 基因水平 Burden 聚合检验
在设定 3 个同向稀有变异因果基因（`ZmGene_040`、`ZmGene_110`、`ZmGene_165`）的场景下，常规单变异 GWAS 受限于低携带数与严格多重检验阈值漏检了 2/3；按基因聚合后，Burden 检验全部命中且无假阳性。

![GWAS vs Burden Manhattan Plot](figures/02_gwas_vs_burden_manhattan.png)

### 3. 单变异 GWAS QQ 图
大部分位点紧贴对角期望线，说明模型背景分布正常、未出现明显假阳性膨胀，右上角偏离点对应真实因果信号。

![GWAS QQ Plot](figures/03_gwas_qqplot.png)

## 快速复现（Quick Start）

```bash
# 1. 克隆仓库并进入目录
git clone git@github.com:poollishalfgod-web/maize-rare-variant-mini-pipeline.git
cd maize-rare-variant-mini-pipeline

# 2. 创建 Python 虚拟环境并安装依赖
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 3. 确保已安装 R 及 ggplot2 后一键运行全流程
chmod +x run_all.sh
./run_all.sh
```

## 方法说明与局限

* **数据说明**：群体基因型与开花期表型为参数化模拟数据，旨在纯 CPU 环境下清晰验证稀有变异聚合的统计功效；启动子模块支持优先读取本地真实玉米 FASTA 序列。
* **统计假设**：当前基因水平检验采用基础 Burden 累加模型，假设同一基因内稀有变异效应方向一致；若存在正负双向效应相互抵消的场景，需进一步引入方差组分检验（如 SKAT / SKAT-O）。

