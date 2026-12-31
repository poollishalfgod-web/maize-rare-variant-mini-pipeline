#!/usr/bin/env python3
"""
03_seq_context.py
下载真实玉米开花期/驯化基因上游 2 kb 启动子 FASTA，
使用 Biopython (SeqIO) 和正则表达式 re 统计 GC 含量、植物调控基序并提取变异侧翼 +-100 bp 窗口。
"""

import json
import re
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# 经典玉米开花期基因 (zcn8, id1, zmm4) 与驯化基因 (tb1)
TARGET_GENES = [
    ("zcn8", "Flowering time (FT homolog)"),
    ("id1", "Flowering time (Indeterminate1)"),
    ("zmm4", "Flowering transition (MADS-box)"),
    ("tb1", "Domestication (Teosinte branched1)"),
]

# 常见植物启动子顺式调控基序 (正则表达式)
PLANT_MOTIFS = {
    "TATA_box": r"TATA[AT]A[AT]",
    "G_box": r"CACGTG",
    "CAAT_box": r"CCAAT",
    "ABRE_core": r"ACGTG",
}


def fetch_promoter_ensembl(symbol: str, upstream_bp: int = 2000) -> tuple[str, str] | None:
    """通过 Ensembl Plants REST API 获取玉米基因上游 2 kb 启动子序列。"""
    base = "https://rest.ensembl.org"
    headers_json = {"Accept": "application/json", "User-Agent": "maize-mini-pipeline/1.0"}
    headers_text = {"Accept": "text/plain", "User-Agent": "maize-mini-pipeline/1.0"}

    lookup_url = f"{base}/lookup/symbol/zea_mays/{symbol}"
    req1 = urllib.request.Request(lookup_url, headers=headers_json)
    with urllib.request.urlopen(req1, timeout=15) as resp:
        info = json.loads(resp.read().decode("utf-8"))

    gene_id = info["id"]
    chrom = info.get("seq_region_name", "NA")
    strand = info.get("strand", 1)

    seq_url = f"{base}/sequence/id/{gene_id}?expand_5prime={upstream_bp};type=genomic"
    req2 = urllib.request.Request(seq_url, headers=headers_text)
    with urllib.request.urlopen(req2, timeout=20) as resp:
        full_seq = resp.read().decode("utf-8").strip().upper()

    promoter_seq = full_seq[:upstream_bp]
    desc = f"{gene_id} chr={chrom} strand={strand} upstream_{upstream_bp}bp source=EnsemblPlants"
    return promoter_seq, desc


def build_offline_fallback(upstream_bp: int = 2000, seed: int = 2026) -> list[SeqRecord]:
    """若网络无法连接 Ensembl，则生成带植物基序的玉米 GC 特征模拟启动子用于离线测试。"""
    rng = np.random.default_rng(seed)
    bases = np.array(["A", "T", "C", "G"])
    probs = [0.27, 0.27, 0.23, 0.23]
    records = []
    for symbol, role in TARGET_GENES:
        seq_list = list(rng.choice(bases, size=upstream_bp, p=probs))
        # 植入若干典型基序
        seq_list[1965:1972] = list("TATAAAT")
        seq_list[1480:1486] = list("CACGTG")
        seq_list[1850:1855] = list("CCAAT")
        rec = SeqRecord(
            Seq("".join(seq_list)),
            id=f"{symbol}_promoter_2kb",
            description=f"{role} source=OfflineFallback",
        )
        records.append(rec)
    return records


def download_or_load_promoters(fasta_path: Path, upstream_bp: int = 2000) -> list[SeqRecord]:
    """优先复用本地 FASTA；若不存在则在线拉取真实玉米 B73 启动子。"""
    if fasta_path.exists() and fasta_path.stat().st_size > 0:
        print(f"[INFO] 检测到已有本地序列文件，直接读取: {fasta_path}")
        return list(SeqIO.parse(fasta_path, "fasta"))

    records: list[SeqRecord] = []
    print("[INFO] 正在从 Ensembl Plants 拉取真实玉米 B73 启动子序列...")
    for symbol, role in TARGET_GENES:
        try:
            seq_str, desc = fetch_promoter_ensembl(symbol, upstream_bp=upstream_bp)
            rec = SeqRecord(
                Seq(seq_str),
                id=f"{symbol}_promoter_2kb",
                description=f"{role} | {desc}",
            )
            records.append(rec)
            print(f"  -> 成功下载 {symbol} ({len(seq_str)} bp)")
        except (urllib.error.URLError, TimeoutError, KeyError) as exc:
            print(f"  -> 跳过 {symbol} (网络或接口异常: {exc})")

    if not records:
        print("[WARN] 当前网络未能连接 Ensembl Plants，自动切换为离线模拟序列以跑通流程。")
        records = build_offline_fallback(upstream_bp=upstream_bp)

    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, fasta_path, "fasta")
    return records


def calc_gc_pct(seq_str: str) -> float:
    """计算 DNA 序列的 GC 含量百分比。"""
    if not seq_str:
        return 0.0
    gc_count = seq_str.count("G") + seq_str.count("C")
    return round(gc_count / len(seq_str) * 100.0, 2)


def main() -> None:
    data_dir = Path("data")
    results_dir = Path("results")
    data_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)

    fasta_path = data_dir / "maize_promoters_2kb.fasta"
    download_or_load_promoters(fasta_path, upstream_bp=2000)

    # 使用 Biopython SeqIO 解析 FASTA 并统计基序与变异侧翼 +-100 bp 窗口
    summary_rows = []
    flanking_records = []
    variant_offset = 1500  # 对应 TSS 上游 -500 bp 处的候选调控变异
    flank_bp = 100

    for record in SeqIO.parse(fasta_path, "fasta"):
        seq_str = str(record.seq).upper()
        seq_len = len(seq_str)

        # 提取变异位点侧翼 +-100 bp 窗口 (共 201 bp)
        win_start = max(0, variant_offset - flank_bp)
        win_end = min(seq_len, variant_offset + flank_bp + 1)
        flank_seq = seq_str[win_start:win_end]

        flanking_records.append(
            SeqRecord(
                Seq(flank_seq),
                id=f"{record.id}_var_minus500_flank100",
                description=f"window={win_start + 1}-{win_end} len={len(flank_seq)}bp",
            )
        )

        row = {
            "gene_promoter": record.id,
            "length_bp": seq_len,
            "gc_pct_2kb": calc_gc_pct(seq_str),
            "flank_gc_pct": calc_gc_pct(flank_seq),
            "flank_len_bp": len(flank_seq),
        }
        for motif_name, pattern in PLANT_MOTIFS.items():
            hits = list(re.finditer(pattern, seq_str))
            row[f"{motif_name}_count"] = len(hits)

        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(results_dir / "promoter_motif_summary.csv", index=False)
    SeqIO.write(flanking_records, results_dir / "promoter_flanking_windows.fasta", "fasta")

    print("\n[DONE] 启动子调控基序与侧翼窗口分析完成:")
    print(summary_df.to_string(index=False))
    print("[OUT]  data/maize_promoters_2kb.fasta")
    print("[OUT]  results/promoter_motif_summary.csv, results/promoter_flanking_windows.fasta")


if __name__ == "__main__":
    main()
