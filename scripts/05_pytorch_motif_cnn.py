#!/usr/bin/env python3
"""
05_pytorch_motif_cnn.py
纯 CPU 极简 1D-CNN：在 201 bp 模拟玉米启动子窗口中自动识别植物 G-box (CACGTG) 基序，
并在训练完成后解析卷积核权重，展示模型自主学到的碱基序列特征。
"""

from pathlib import Path
import time
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset

BASES = ["A", "C", "G", "T"]
BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
MOTIF = "CACGTG"  # 经典植物顺式调控元件 G-box


def generate_dataset(
    n_samples: int = 1200,
    seq_len: int = 201,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """生成正负各半的 201 bp 玉米 GC 特征序列，仅在正样本随机位置植入 G-box。"""
    rng = np.random.default_rng(seed)
    probs = [0.27, 0.23, 0.23, 0.27]  # 贴近玉米启动子约 46% GC 含量
    n_pos = n_samples // 2

    X = np.zeros((n_samples, 4, seq_len), dtype=np.float32)
    y = np.zeros(n_samples, dtype=np.float32)

    for i in range(n_samples):
        seq = "".join(rng.choice(BASES, size=seq_len, p=probs))
        # 清理随机碰撞产生的 G-box，确保标签干净
        seq = seq.replace(MOTIF, "CACGTA")

        if i < n_pos:
            pos = int(rng.integers(20, seq_len - 20 - len(MOTIF)))
            seq = seq[:pos] + MOTIF + seq[pos + len(MOTIF):]
            y[i] = 1.0

        # One-Hot 独热编码 -> (4, seq_len)
        for j, ch in enumerate(seq):
            X[i, BASE_TO_IDX[ch], j] = 1.0

    # 打乱样本顺序
    perm = rng.permutation(n_samples)
    return X[perm], y[perm]


class MotifCNN(nn.Module):
    """极简单层 1D-CNN：卷积扫基序 -> ReLU 激活 -> 全局最大池化 -> 线性分类。"""

    def __init__(self, n_filters: int = 8, kernel_size: int = 8) -> None:
        super().__init__()
        self.conv = nn.Conv1d(in_channels=4, out_channels=n_filters, kernel_size=kernel_size)
        self.relu = nn.ReLU()
        self.fc = nn.Linear(n_filters, 1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        h = self.relu(self.conv(x))      # (batch, n_filters, seq_len - kernel_size + 1)
        pooled = h.max(dim=2).values     # 取每个卷积核在整条序列上的最高匹配得分
        return self.fc(pooled).squeeze(1)


def evaluate(model: nn.Module, loader: DataLoader) -> float:
    """计算二分类准确率。"""
    model.eval()
    correct, total = 0, 0
    with torch.no_grad():
        for xb, yb in loader:
            preds = (torch.sigmoid(model(xb)) >= 0.5).float()
            correct += int((preds == yb).sum().item())
            total += len(yb)
    return correct / total


def main() -> None:
    t0 = time.time()
    torch.manual_seed(42)
    results_dir = Path("results")
    results_dir.mkdir(parents=True, exist_ok=True)

    # 1. 生成数据并按 8:2 划分训练集 / 测试集
    X, y = generate_dataset(n_samples=1200, seq_len=201, seed=42)
    split = int(len(X) * 0.8)

    train_loader = DataLoader(
        TensorDataset(torch.from_numpy(X[:split]), torch.from_numpy(y[:split])),
        batch_size=64,
        shuffle=True,
    )
    test_loader = DataLoader(
        TensorDataset(torch.from_numpy(X[split:]), torch.from_numpy(y[split:])),
        batch_size=64,
        shuffle=False,
    )

    # 2. 初始化极简 1D-CNN 并训练 20 轮
    model = MotifCNN(n_filters=8, kernel_size=8)
    criterion = nn.BCEWithLogitsLoss()
    optimizer = torch.optim.Adam(model.parameters(), lr=0.02)

    history = []
    epochs = 20
    print(f"[INFO] 开始在 CPU 上训练 1D-CNN (训练样本: {split}, 测试样本: {len(X) - split})...")
    for epoch in range(1, epochs + 1):
        model.train()
        running_loss = 0.0
        for xb, yb in train_loader:
            optimizer.zero_grad()
            logits = model(xb)
            loss = criterion(logits, yb)
            loss.backward()
            optimizer.step()
            running_loss += float(loss.item()) * len(yb)

        avg_loss = running_loss / split
        train_acc = evaluate(model, train_loader)
        test_acc = evaluate(model, test_loader)
        history.append(
            {
                "epoch": epoch,
                "train_loss": round(avg_loss, 4),
                "train_acc": round(train_acc, 4),
                "test_acc": round(test_acc, 4),
            }
        )
        if epoch in (1, 5, 10, 15, 20):
            print(
                f"  Epoch {epoch:02d}/{epochs} | "
                f"Loss: {avg_loss:.4f} | Train Acc: {train_acc * 100:.1f}% | Test Acc: {test_acc * 100:.1f}%"
            )

    pd.DataFrame(history).to_csv(results_dir / "cnn_training_history.csv", index=False)

    # 3. 透视模型：把对正样本贡献最大的卷积核权重翻译成碱基共识序列
    fc_weights = model.fc.weight.detach().numpy()[0]
    conv_weights = model.conv.weight.detach().numpy()  # (n_filters, 4, kernel_size)
    order = np.argsort(fc_weights)[::-1]

    filter_rows = []
    for rank, idx in enumerate(order, start=1):
        consensus = "".join(BASES[i] for i in conv_weights[idx].argmax(axis=0))
        filter_rows.append(
            {
                "rank": rank,
                "filter_id": int(idx),
                "fc_weight": round(float(fc_weights[idx]), 4),
                "learned_consensus": consensus,
                "contains_gbox_core": "ACGT" in consensus or MOTIF in consensus,
            }
        )
    filter_df = pd.DataFrame(filter_rows)
    filter_df.to_csv(results_dir / "cnn_learned_motifs.csv", index=False)

    elapsed = time.time() - t0
    print(f"\n[DONE] 训练完成，总耗时: {elapsed:.2f} 秒 | 最终测试集准确率: {test_acc * 100:.1f}%")
    print(f"[INFO] 真实植入基序: {MOTIF} | 排名前 3 的正向卷积核自主学到的序列:")
    print(filter_df.head(3).to_string(index=False))
    print("[OUT]  results/cnn_training_history.csv, results/cnn_learned_motifs.csv")


if __name__ == "__main__":
    main()
