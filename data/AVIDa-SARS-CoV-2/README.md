# AVIDa-SARS-CoV-2

来自 [COGNANO/AVIDa-SARS-CoV-2](https://huggingface.co/datasets/COGNANO/AVIDa-SARS-CoV-2)，两只用 SARS-CoV-2 spike 蛋白免疫的羊驼的 VHH 结合数据集，覆盖野生型与多种变异株抗原。论文：[A SARS-CoV-2 Interaction Dataset and VHH Sequence Corpus for Antibody Language Models (NeurIPS 2024)](https://arxiv.org/abs/2405.18749)。

## 文件

| 文件 | 说明 |
|---|---|
| `AVIDa-SARS-CoV-2_train.xlsx` | 训练集，49,685 行 × 7 列，工作表 `train` |
| `AVIDa-SARS-CoV-2_test.xlsx` | 测试集，27,318 行 × 7 列，工作表 `test` |
| `split_summary.json` | 统计、校验信息、各抗原样本数与跨划分重复情况 |

两个文件列结构完全相同。

## 列

| 列 | 说明 |
|---|---|
| `vhh_chain` | VHH 氨基酸序列（原样） |
| `antigen_name` | 抗原类型，如 `WT_cell`、`Omicron_bead`；后缀 `_cell` / `_bead` 表示淘选时抗原的展示方式（细胞表面 / 磁珠） |
| `antigen_seq` | 抗原氨基酸序列，长度 521–1,328 aa（原样，含信号肽等完整构建序列） |
| `source` | 常量 `AVIDa-SARS-CoV-2` |
| `literate` | `paper:arXiv:2405.18749;subject_species:alpaca;subject_name:<puta\|christy>;subject_sex:<male\|female>;split:<train\|test>` |
| `method` | 常量 `phage display;NGS`：噬菌体展示淘选 + NGS 读段比例统计检验标注 |
| `bind` | 1 结合 / 0 不结合 |

## 划分（沿用数据集自带的 train / test）

原始仓库直接提供 `train.csv` 与 `test.csv`，其划分方式为**按动物**：一只羊驼的全部数据作训练，另一只作测试。本目录按此拆成两个文件，未做任何重切分。与论文 Table 3 一致：

| 文件 | 动物 | bind=1 | bind=0 | 合计 | 抗原数 |
|---|---|---|---|---|---|
| `AVIDa-SARS-CoV-2_train.xlsx` | Alpaca P（puta, male） | 15,400 | 34,285 | 49,685 | 17 |
| `AVIDa-SARS-CoV-2_test.xlsx` | Alpaca C（christy, female） | 6,602 | 20,716 | 27,318 | 12 |

## 需要留意的三点

1. **跨划分重复**：按动物划分后，有 264 条 VHH 序列在两个文件中都出现，其中 **203 个 `(vhh_chain, antigen_name)` 组合完全相同的记录同时存在于训练集和测试集**（标签一致、无冲突，因为同一 VHH 在两只羊体内都被检出）。若需要严格序列不重叠的评测，需额外按 VHH 序列去重。
2. **抗原分布不对齐**：仅在磁珠格式下淘选的 5 个抗原（`Alpha_bead`、`Beta_bead`、`Delta_bead`、`Kappa_bead`、`Lambda_bead`）只出现在训练集，因此训练集 17 个抗原、测试集 12 个抗原。
3. **抗原序列较长**：包含完整 spike 构建序列（521–1,328 aa），未裁剪为 RBD 或去信号肽。

## 校验

- train / test 行数与结合数（15,400+34,285=49,685；6,602+20,716=27,318）与论文 Table 3 逐项一致
- train ∩ test 行交集为 0，并集等于全量 77,003 行
- 两个文件回读后逐行哈希与源 CSV 独立重算一致；无空单元格；17 个抗原序列一一对应

## 许可

原始数据集许可为 **CC BY-NC 4.0**（仅限非商业用途）。引用：

```bibtex
@inproceedings{tsuruta2024sars,
  title={A {SARS}-{C}o{V}-2 Interaction Dataset and {VHH} Sequence Corpus for Antibody Language Models},
  author={Tsuruta, Hirofumi and Yamazaki, Hiroyuki and Maeda, Ryota and Tamura, Ryotaro and Imura, Akihiro},
  booktitle={Advances in Neural Information Processing Systems 37},
  year={2024}
}
```
