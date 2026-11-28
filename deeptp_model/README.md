# DeepTP 整理版源码

本目录将原来的 Notebook/单文件脚本整理为可复现的训练、评估和预测工程。原目录中的文件不会被移动或覆盖。

## 现有测试集结论

`new_project/data_split.csv` 中确实定义了独立名称的三部分数据：

| 划分 | 样本数 | 非毒素（0） | 毒素（1） |
|---|---:|---:|---:|
| train | 18,351 | 11,446 | 6,905 |
| validation | 3,933 | 2,453 | 1,480 |
| test | 3,933 | 2,453 | 1,480 |

修正版训练脚本使用 validation 选择最佳 epoch 和阈值，test 仅用于最后评估；这比旧版 Notebook 更规范。

但是，原始 `Toxin_nonToxin.csv` 有 17 个完全相同、标签却相反的冲突序列。当前 `data_split.csv` 中有 9 个冲突序列跨越两个数据划分，其中 6 个同时出现在 train 和 test。因此当前 test 虽然存在，但仍有精确序列泄漏，不能直接宣称为严格独立测试集。

整理版的 `prepare_split.py` 会在序列层面去重，并默认拒绝标签冲突。若确认要删除冲突序列后继续，可显式传入 `--conflict-policy drop`。

## 目录结构

```text
DeepTP_source_clean/
├─ src/deeptp/              # 模型、编码、指标、划分和运行工具
├─ tests/                   # 核心烟雾测试
├─ data/                    # 数据集、划分文件和预测输入
├─ models/                  # 已训练 checkpoint
├─ results/                 # 指标、训练历史和预测结果
├─ reports/                 # 数据审计报告
├─ audit_dataset.py         # 检查重复、冲突和跨划分泄漏
├─ prepare_split.py         # 生成序列级无泄漏 train/validation/test
├─ train.py                 # 训练 DeepTP
├─ evaluate.py              # 在指定划分上评估 checkpoint
├─ predict.py               # 对 FASTA 批量预测
└─ requirements.txt
```

## 安装

建议 Python 3.10–3.12：

```powershell
cd "E:\红蚂蚁\03.script\DeepTp_New20260925\DeepTP_source_clean"
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

如需 GPU，请按照 PyTorch 官方安装命令安装与本机 CUDA 匹配的版本，再安装其余依赖。

## 推荐运行顺序

### 1. 审计现有数据与划分

```powershell
python audit_dataset.py `
  --data data\Toxin_nonToxin.csv `
  --split data\data_split_legacy.csv `
  --output-dir reports
```

### 2. 生成无精确序列泄漏的新划分

下列命令会删除标签冲突的序列，并在唯一序列层面执行 70%/15%/15% 分层划分：

```powershell
python prepare_split.py `
  --data data\Toxin_nonToxin.csv `
  --output data\data_split_clean.csv `
  --conflicts reports\conflicting_sequences_dropped.csv `
  --conflict-policy drop
```

### 3. 训练

```powershell
python train.py `
  --data data\Toxin_nonToxin.csv `
  --split data\data_split_clean.csv `
  --output-dir results\clean_run `
  --epochs 50
```

训练阶段只使用 validation 选择最佳 epoch 和 Youden J 阈值。test 在模型固定后评估一次。

### 4. 单独评估

```powershell
python evaluate.py `
  --data data\Toxin_nonToxin.csv `
  --split data\data_split_clean.csv `
  --checkpoint results\clean_run\best_model.pth `
  --partition test `
  --output results\clean_run\test_metrics.json
```

### 5. 预测新 FASTA

```powershell
python predict.py `
  --checkpoint models\best_model_legacy.pth `
  --input data\RA_BA_peptides.fasta `
  --output results\RA_BA_peptides_predictions.tsv
```

## 模型结构

- 输入：最大100 aa；每个位置为20维氨基酸 one-hot + 位置编码 + 归一化长度，共22维。
- 输入适配：`Conv1d(22, 32, kernel_size=1)`。
- CNN支路：3个卷积模块，通道数64、128、256。
- RNN支路：2层双向GRU，隐藏维度64。
- 注意力：`Linear(128,64) → Tanh → Linear(64,1)`。
- 融合分类头：384 → 256 → 128 → 64 → 2。

## 与旧文件的对应关系

| 旧文件 | 整理后 |
|---|---|
| `Toxin_train_V2.ipynb` / `run_deeptp_corrected.py` | `train.py` + `src/deeptp/training.py` |
| `Toxin_prediction_V2.ipynb` / `run_prediction_corrected.py` | `predict.py` + `src/deeptp/inference.py` |
| 随机逐行划分 | `prepare_split.py`，按唯一序列划分 |
| 重复的模型定义 | `src/deeptp/model.py` 单一来源 |
| 重复的编码逻辑 | `src/deeptp/data.py` 单一来源 |
| 手工检查测试集 | `audit_dataset.py` 自动生成报告 |

## 方法学注意事项

1. 旧版 `Toxin_train_V2.ipynb` 每轮查看测试集并据此保存模型、选择阈值，因此旧版测试指标存在乐观偏倚。
2. 当前 legacy checkpoint 对应旧数据处理/旧划分；更换无泄漏划分后必须重新训练，不能沿用原测试指标。
3. 输入序列必须全部由20种标准氨基酸组成，长度为5–100 aa；整理版默认拒绝非法字符和过长序列。
4. `RA_BA_peptides.fasta` 是待预测数据，没有真实标签，不能当作模型性能测试集。

