## 抗原抗体结合预测任务

我们从各大公开数据库中整合了大量抗原抗体配对数据，并进行筛选去重，筛选出一个大规模的病毒抗体配对数据集。该数据集可用于训练抗体生成模型与抗原抗体结合预测模型。

### 任务输入输出

模型输入为**抗原序列、抗体轻重链序列**，输出为一个能否结合的0/1标签

### 数据集来源

正样本来自从各个公开数据库中收集的抗原抗体配对数据，主要有两个来源：

1. 公开数据库：从**公开数据库中挖掘抗原抗体配对数据**(PDB、SAbDab…)，这类公开数据库中只会记录实验证明能够结合的正样本，所以负样本通过构造的方式给出，将抗原按照50%的相似度聚类，然后将不同簇的抗原抗体进行重配充当负样本。
2. 已发表的结合预测文章：这部分数据来自结合预测任务已发表的数据集类和模型类文章，正负样本有实验验证。


### 任务评估

使用外部测试集进行评估，对收集到的数据集，设置一个抗原相似度阈值或者抗体相似度阈值，进行训练集、验证集和测试集的划分，使用测试集的分类指标进行评估。

---

## 数据目录

所有数据集放在 `data/` 下，每个数据集一个子目录，表格均为 Excel（`.xlsx`），子目录内另有该数据集的 `README.md` 说明与统计文件。

| 子目录 | 文件 | 记录数 | 抗体类型 | bind 标签 | 来源 |
|---|---|---|---|---|---|
| [`data/antibody_antigen_interaction/`](data/antibody_antigen_interaction/) | `antibody_antigen_interaction.xlsx` | 29,354 | Fv（轻链 + 重链） | 无（均为实验/结构证实的结合配对） | 公开数据库整合（PAD、ASD、SAbDab、SAAINT 等） |
| [`data/AVIDa-hIL6/`](data/AVIDa-hIL6/) | `AVIDa-hIL6_standardized.xlsx` | 573,891 | VHH | `bind` 0/1（1 共 20,980） | COGNANO/AVIDa-hIL6，arXiv:2306.03329 |
| [`data/AVIDa-SARS-CoV-2/`](data/AVIDa-SARS-CoV-2/) | `AVIDa-SARS-CoV-2_train.xlsx`、`AVIDa-SARS-CoV-2_test.xlsx` | 49,685 / 27,318 | VHH | `bind` 0/1 | COGNANO/AVIDa-SARS-CoV-2，arXiv:2405.18749 |

### 派生数据集与构建脚本

只有正样本的表（如 `antibody_antigen_interaction`）可以用 [`scripts/`](scripts/) 下的两个脚本
构建成 **1:1 正负样本数据集** 并做**抗原不相交**的 train/val/test 划分：

| 脚本 | 作用 |
|---|---|
| [`scripts/01_cluster_antigen_build_negatives.py`](scripts/01_cluster_antigen_build_negatives.py) | 对抗原侧做序列聚类，按“不同簇之间抗原-抗体重组”构造负样本 |
| [`scripts/02_split_train_val_test.py`](scripts/02_split_train_val_test.py) | 按抗原序列相似度（默认 ≤95%）划分 train/val/test，并装配 1:1 数据集 |
| [`scripts/build_dataset_1to1.sh`](scripts/build_dataset_1to1.sh) | 一键执行上面两步 |

已在 `antibody_antigen_interaction` 上构建完成，产物在
[`data/antibody_antigen_interaction/bind_dataset/`](data/antibody_antigen_interaction/bind_dataset/)
（`train.csv` / `val.csv` / `test.csv` + 审计摘要），构建方法与统计见
[`scripts/README.md`](scripts/README.md) 与该目录的 `README.md`。

### 列说明

两类表结构分别对应两种抗体输入形式。

**Fv 表**（`antibody_antigen_interaction`，8 列，无标签）：

`light_chain, heavy_chain, cdrh3, antigen_name, antigen_seq, source, literate, method`

**VHH 表**（两个 AVIDa 数据集，7 列）：

`vhh_chain, antigen_name, antigen_seq, source, literate, method, bind`

| 列 | 含义 |
|---|---|
| `light_chain` / `heavy_chain` | 抗体轻链、重链氨基酸序列 |
| `vhh_chain` | 纳米抗体（VHH）氨基酸序列 |
| `cdrh3` | 重链 CDR3 序列 |
| `antigen_name` | 抗原名称 / 类型 |
| `antigen_seq` | 抗原氨基酸序列 |
| `source` | 数据来源数据库或数据集，多条以 `;` 分隔 |
| `literate` | 原始出处与元信息，`key:value` 形式、以 `;` 分隔（如 `pdb_id`、`resolution`、`pmid`、健康受试动物、官方划分等） |
| `method` | 实验方法（如 `X-RAY DIFFRACTION`、`phage display;NGS`） |
| `bind` | 0/1 标签，1 表示结合、0 表示不结合 |

### 数据许可

- `AVIDa-hIL6`、`AVIDa-SARS-CoV-2`：数据来自 [COGNANO](https://huggingface.co/COGNANO)，原始许可为 **CC BY-NC 4.0**（仅限非商业用途），使用请引用各自论文。
- `antibody_antigen_interaction`：由公开数据库（PAD、ASD、SAbDab、SAAINT、MAGE、PLAbDab 等）整合而来，使用时请遵循各原始数据库的使用条款。
