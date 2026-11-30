# scripts — 抗原聚类 / 跨簇负样本构造 / train-val-test 划分

本目录实现两件事，并给出把 `antibody_antigen_interaction` 构建成 **1:1 正负样本数据集**
的完整流程：

| 文件 | 作用 |
|---|---|
| [`01_cluster_antigen_build_negatives.py`](01_cluster_antigen_build_negatives.py) | 对抗原侧做序列聚类，并按“不同簇之间抗原-抗体重组”构造负样本（负样本池） |
| [`02_split_train_val_test.py`](02_split_train_val_test.py) | 按抗原序列相似度（默认 ≤95%）划分 train/val/test，并从负样本池装配出 1:1 数据集 |
| [`build_dataset_1to1.sh`](build_dataset_1to1.sh) | 一键跑完上面两步（本仓库构建数据集时使用的入口） |

## 依赖

* `mmseqs2`（必需）与 `cd-hit`（推荐，用于补足 mmseqs 对超短序列的盲区、以及抗体去重/审计）
* Linux 或 WSL；Python 3 + numpy + pandas（不需要 Biopython）
* Windows 下通过 WSL 运行，例如：

```bash
wsl -e bash /mnt/c/Users/Administrator/Desktop/fold_metric/antibody_data/scripts/build_dataset_1to1.sh
```

## 相似度与聚类定义（两个脚本共用）

每条 mmseqs 比对给出三个量：

| 量 | 含义 |
|---|---|
| `fident` | 一致残基 / 比对长度 |
| `qcov` / `tcov` | query / target 被该比对覆盖的比例 |
| `ident_shorter` | 一致残基 / **较短序列**长度（片段、包含关系由它刻画） |

两条抗原被判为“**相似**”当且仅当满足下面任一条（阈值 `--identity` / `--coverage`）：

1. `fident >= identity` **且** `min(qcov, tcov) >= coverage`（覆盖双方大部分的真实比对）；或
2. `ident_shorter >= identity`（短序列大部分一致地落在长序列里，即片段/包含）。

**簇 = 该关系的连通分量**，因此“不同簇”的两条抗原必然不满足上面任一条（受 mmseqs 召回率限制，
故有 `--retrieval-identity` 与独立的验证搜索）。另外，同一阈值下 cd-hit 的簇会被并入：
mmseqs 无法索引短于其 k-mer 长度的序列，6–10 aa 的短肽是它的盲区，而 cd-hit 能发现这些
“短肽包含于长蛋白”的配对；cd-hit 的身份定义正是 `一致残基/较短序列长度`，与上面的规则 2 一致，
并入只会让簇更严格。

由此：

* **负样本** = 抗体 + 来自不同簇的抗原（不会是与已知抗原相同或近似的片段/结构域）；
* **划分** = 整个簇（split unit）整体分到同一个集合，故任意跨集合抗原对 < 阈值。

## 01 — 抗原聚类 + 跨簇负样本

```bash
python3 01_cluster_antigen_build_negatives.py \
  --input  ../data/antibody_antigen_interaction/antibody_antigen_interaction.csv \
  --outdir ../data/antibody_antigen_interaction/derived \
  --identity 0.5 --coverage 0.5 --candidates-per-positive 3
```

* 抗原聚类：`--identity`（默认 0.5，与数据集 README 一致），`--coverage`（默认 0.5）。
* 负样本规则：对每条正样本 `(抗体 Ab, 抗原 Ag)`，从 **与 Ag 不同簇** 的抗原里取供体 Ag'，
  且排除 **Ab 所有已知结合抗原所在的簇**（避免误把真实结合当负样本）；每个正样本生成
  `--candidates-per-positive` 个候选（`--donor-strategy same_name_first` 可优先同名抗原做 hard negative）。
* 输出（`--outdir`）：
  * `antigen_components_id<NNN>.csv`：每条唯一抗原的序列、名称、簇 id、簇大小、簇代表。
  * `negatives_pool_id<NNN>.csv`：候选负样本（`bind=0`），含 `host_pair_id`、`host_component`、
    `donor_antigen_id`、`donor_component`、`donor_name_match`。
  * `cluster_stats.json`：参数、mmseqs 命令、聚类与负样本统计。

> 该池是“负样本候选池”：最终每个正样本只取 1 条，且要求供体抗原最终落在同一个 split
> （见 02），否则同一条抗原会出现在两个集合里。

## 02 — train/val/test 划分 + 1:1 装配

```bash
python3 02_split_train_val_test.py \
  --input  ../data/antibody_antigen_interaction/antibody_antigen_interaction.csv \
  --antigen-table ../data/antibody_antigen_interaction/derived/antigen_components_id050.csv \
  --negatives-pool ../data/antibody_antigen_interaction/derived/negatives_pool_id050.csv \
  --outdir ../data/antibody_antigen_interaction/dataset_1to1 \
  --identity 0.95 --coverage 0.8 --ratios 0.7,0.15,0.15
```

流程：

1. **split unit**：按上面的规则在 `--identity`（默认 0.95）建连通分量（并入 cd-hit 簇）。
2. **分配**：以“该簇的正样本条数”为权重，贪心（LPT）把整个 unit 分到 train/val/test，使比例接近
   `--ratios`。
3. **验证搜索 + 修复**：再用更高灵敏度（`--verify-sensitivity 9.5`，阈值 93%）独立搜一遍，
   若发现跨集合仍满足相似规则的抗原对，则合并相应 unit 并重新分配（最多 5 轮）。本数据上
   violations=0，未触发修复。
4. **抗体去泄漏**：`--antibody-dedup cluster`（默认，cd-hit 90% 的抗体簇）保证同一抗体/抗体簇
   只出现在一个集合；`exact` 只按完全相同抗体去重，`none` 关闭。被移到其他集合的行会被丢弃，
   因此最终比例与 `--ratios` 不完全相等（比例是去重前的目标）。
5. **负样本装配**：优先用 01 的池中“供体抗原也在同一 split”的候选；不够时在同一 split 内按同样规则
   采样。约束：供体簇 ≠ 该抗体任一已知抗原的簇、供体与已知抗原同 split、`(抗体, 供体抗原)` 唯一。
6. **审计**：跨集合抗原相似度（两个判据的最大值、违规对数）、抗体泄漏、负样本的供体/已知抗原
   相似度（重跑一次 50% 比对）、每类的条数；写 `split_audit.json` 与 `split_summary.md`。

输出（`--outdir`）：`train.csv`、`val.csv`、`test.csv`、`split_units.csv`、
`split_audit.json`、`split_summary.md`。

最终表列：

| 列 | 含义 |
|---|---|
| `row_id` | 行 id：正样本 `<split>_P<序号>`，负样本 `<split>_N<序号>`（全局唯一） |
| `split` | `train` / `val` / `test` |
| `bind` | 1 = 正样本（实验证实结合），0 = 构造的负样本 |
| `pair_id` | 该配对的稳定 id（正样本来自原表；负样本为 `n_sha1(抗体,供体,已知抗原)`） |
| `antibody_id` / `heavy_chain` / `light_chain` / `cdrh3` | 抗体（VHH 只有重链，`light_chain` 为空） |
| `antigen_id` / `antigen_name` / `antigen_seq` | 输入抗原（负样本为**供体**抗原） |
| `antigen_component` / `antigen_unit` | 该抗原 50% 簇 / 95% split unit |
| `host_pair_id` / `host_row_id` | 负样本：它替换掉的那条正样本的 `pair_id` / `row_id` |
| `host_antigen_id` / `host_antigen_name` / `host_antigen_component` | 负样本：该抗体的已知（被替换的）抗原 |
| `negative_source` | 负样本来源：`pool`（01 的池）或 `within_split`（同 split 内采样） |
| `negative_name_match` | 供体抗原与已知抗原同名（便于做 hard negative 分析） |
| `source` / `literate` / `method` | 原始溯源字段（负样本为 `constructed_negative`） |

## 已构建的数据集（antibody_antigen_interaction）

```bash
# 在本目录下：
THREADS=20 bash build_dataset_1to1.sh
```

* 输入：29,354 条正样本、15,206 个抗体、5,476 条唯一抗原序列。
* 抗原聚类（50%）：**274 个簇**，最大簇 4,004 条抗原（22,663 条正样本），155 个单例簇；
  负样本池 88,062 条（每正样本 3 条，覆盖 29,354/29,354 条）。
* split unit（95%）：**721 个 unit**（并入 1,235 个 cd-hit 簇，额外 3 次合并）。
* 划分：`--ratios 0.7,0.15,0.15`（去重前目标），抗体去重后保留 25,616/29,354 条正样本（87.3%），
  最终文件（详见 [`../data/antibody_antigen_interaction/bind_dataset/split_summary.md`](../data/antibody_antigen_interaction/bind_dataset/split_summary.md)；
  本仓库中最终数据集放在 `bind_dataset/`，脚本默认输出目录是 `dataset_1to1/`，中间产物 `derived/` 未入库）：

| split | 行数 | 正 | 负 | 抗原 | 抗体 | unit |
|---|---:|---:|---:|---:|---:|---:|
| train | 40,414 | 20,207 | 20,207 | 3,052 | 11,080 | 228 |
| val | 5,886 | 2,943 | 2,943 | 1,087 | 1,831 | 205 |
| test | 4,932 | 2,466 | 2,466 | 933 | 1,761 | 198 |

  负样本来源：17,918 条来自 01 的池，7,698 条在同一 split 内采样。

* 审计结论：跨集合抗原 `fident` 最大 **0.949**、`ident_shorter` 最大 **0.949**（均 < 0.95），
  违规 0 对；cd-hit 在 95% 下 1,235 个抗原簇没有一个跨集合；抗体/抗体簇跨集合数为 0；
  负样本的供体 vs 已知抗原 `fident` 最大 **0.478**、`ident_shorter` 最大 **0.475**，
  没有一对在 ≥50% 覆盖下达到 50% 一致。

## 注意事项与取舍

* **50% 聚类很粗**：病毒抗原高度冗余，274 个簇里最大簇占 73% 的抗原。因此大多数正样本的负样本
  供体来自其余 273 个簇（跨家族），这是数据集 README 中“50% 相似度聚类后跨簇重组”的直接结果；
  想要更难的负样本可改用 `--identity 0.7/0.8` 重新聚类，或 `--donor-strategy same_name_first`。
* **负样本存在“其实能结合”的可能**：重组只排除了已知配对与同一簇，没有实验证据证明供体不结合。
  这是该类构造方法的固有局限，使用时应在测试指标解释上注意。
* **抗体去重会丢弃 val/test 的部分正样本**（本数据约 13%），所以 `--ratios` 是去重前的目标；
  想保留全部正样本可用 `--antibody-dedup none`，但同一抗体可能出现在多个集合（审计会给出数量）。
* **超短抗原**（<10 aa，本数据 313 条 <20 aa）：mmseqs 无法索引，由 cd-hit 补上包含关系；
  `--cd-hit none` 可关闭但会失去这层保护。
* 所有随机性（负样本采样、行顺序）由 `--seed` 固定；cd-hit 固定 `-T 1`（多线程下其贪心聚类
  不可复现）。因此同参数重跑输出逐字节一致。
