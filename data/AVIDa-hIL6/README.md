# AVIDa-hIL6

来自 [COGNANO/AVIDa-hIL6](https://huggingface.co/datasets/COGNANO/AVIDa-hIL6)，用人白细胞介素 6（IL-6）免疫的羊驼 VHH 结合数据集，含野生型与 30 个丙氨酸突变体抗原。论文：[AVIDa-hIL6 (NeurIPS 2023)](https://arxiv.org/abs/2306.03329)。

## 文件

| 文件 | 说明 |
|---|---|
| `AVIDa-hIL6_standardized.xlsx` | 主表，573,891 行 × 7 列，工作表 `AVIDa-hIL6` |
| `summary.json` | 统计与校验信息（行数、标签分布、划分、行哈希等） |
| `per_antigen.csv` | 31 个抗原各自的样本数、结合数、结合率 |

## 列

| 列 | 说明 |
|---|---|
| `vhh_chain` | VHH 氨基酸序列（原样，含 N 端信号肽与 C 端 His6 标签） |
| `antigen_name` | 抗原标签：`IL-6_WTs` 为野生型，`IL-6_P42A` 等为丙氨酸突变体 |
| `antigen_seq` | 抗原氨基酸序列，218 aa（含信号肽，原样） |
| `source` | 常量 `AVIDa-hIL6` |
| `literate` | `paper:arXiv:2306.03329;subject_species:alpaca;subject_name:wizzy;subject_sex:male;split:<train\|test>` |
| `method` | 常量 `phage display;NGS`：噬菌体展示淘选 + NGS 读段比例的双比例 z 检验标注，并按阴性对照去噪 |
| `bind` | 1 结合 / 0 不结合 |

## 统计

- 记录数 **573,891**：`bind=1` 20,980 条（3.66%），`bind=0` 552,911 条
- **38,599** 条唯一 VHH × **31** 个抗原，`(vhh_chain, antigen_name)` 组合无重复
- VHH 长度 100–179 aa；抗原序列统一 218 aa
- 全部记录来自同一只羊驼（alpaca `wizzy`，male），故 `subject_*` 三键恒定

## 官方划分

原始 HuggingFace 仓库只提供全量 CSV，**没有** train/test 文件。本表沿用论文 Table 2 的基准划分（按抗原类型切分），写入 `literate` 的 `split:` 键：

| 集合 | 抗原 | 记录数 | 其中 bind=1 |
|---|---|---|---|
| train | 野生型 + Q45A、D54A、G63A、C72A、L90A、P93A、D99A、F102A、G105A、E108A、T117A、S135A、E138A、F153A、D168A（16 个） | 292,843 | 10,564 |
| test | P42A、T48A、E51A、I57A、I60A、K69A、C78A、S81A、E87A、L120A、L126A、L129A、Q144A、D162A、T165A（15 个） | 281,048 | 10,416 |

以上四项数字与论文 Table 2 完全一致。

## 校验

- 行数与标签分布与论文表 1 一致（573,891 = 20,980 + 552,911）
- 与源 `AVIDa-hIL6.csv` 逐行、逐字段重算哈希一致；无空单元格
- 31 个抗原的 `antigen_seq` 与 `antigen_sequences.csv` 一一对应，无串行

## 许可

原始数据集许可为 **CC BY-NC 4.0**（仅限非商业用途）。引用：

```bibtex
@inproceedings{tsuruta2023avida,
  title={{AVID}a-h{IL}6: A Large-Scale {VHH} Dataset Produced from an Immunized Alpaca for Predicting Antigen-Antibody Interactions},
  author={Tsuruta, Hirofumi and Yamazaki, Hiroyuki and Maeda, Ryota and Tamura, Ryotaro and Wei, Jennifer N. and Mariet, Zelda and Phloyphisut, Poomarin and Shimokawa, Hidetoshi and Ledsam, Joseph R. and Colwell, Lucy and Imura, Akihiro},
  booktitle={Advances in Neural Information Processing Systems 36},
  year={2023}
}
```
