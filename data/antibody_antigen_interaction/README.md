# antibody_antigen_interaction

从公开数据库中挖掘到的抗原-抗体配对数据（Fv：轻链 + 重链）。每条记录都是文献或结构实验证实的**结合配对**，因此没有 `bind` 标签列，可视为全正样本。可以通过将抗原按照50%的相似度聚类，然后将不同簇的抗原抗体进行重配的方式来构造负样本。

## 文件

| 文件 | 说明 |
|---|---|
| `antibody_antigen_interaction.xlsx` | 主表，29,354 行 × 8 列，工作表 `all_standardized_new_format_ant` |
| `filter_summary.json` | 过滤统计（原始行数、保留与删除条数及构成） |
| `source_sets_kept.csv` | 保留记录的来源组合与条数（200 种） |
| `source_sets_removed.csv` | 被删除记录的来源组合与条数（3 种） |

## 列

| 列 | 说明 |
|---|---|
| `light_chain` | 轻链氨基酸序列 |
| `heavy_chain` | 重链氨基酸序列 |
| `cdrh3` | 重链 CDR3 序列 |
| `antigen_name` | 抗原名称，如 `hemagglutinin (ha1 chain)` |
| `antigen_seq` | 抗原氨基酸序列 |
| `source` | 该记录命中的数据库，`;` 分隔，如 `AAACDB;NAS;SAAINT;SabDab` |
| `literate` | 溯源信息，`key:value` 形式、以 `;` 分隔，如 `pdb_id:1EO8;resolution:2.8;pmid:10899782` |
| `method` | 实验方法，如 `X-RAY DIFFRACTION;x-ray diffraction` |

## 统计

- 记录数 **29,354**
- `(light_chain, heavy_chain, antigen_seq)` 组合全部唯一，无跨行重复记录
- 主要来源组合

| 数据库 | 记录数 |
|---|---:|
| MAGE | 17,761 |
| MAAD | 15,559 |
| CoV-AbDab | 14,623 |
| CoVEpiAb | 14,396 |
| SAAINT | 7,101 |
| SabDab | 6,529 |
| PLAbDab | 5,645 |
| ASD | 5,083 |
| PAD | 3,540 |
| AAACDB | 3,271 |
| AbCov | 2,321 |
| PLAbDab-nano | 986 |
| NAS | 890 |
| HA_Abs | 856 |
| CATNAP | 297 |
| EBOVAbDab | 258 |
| TheraSabDab | 192 |
| PoX-AbDab | 3 |
| **合计（去重后）** | **29,354** |

---

## 派生数据集：`bind_dataset/`

用 [`../../scripts/`](../../scripts/) 的两个脚本从本表的 29,354 条正样本构建的
**1:1 正负样本数据集**，train/val/test 三个集合之间的抗原序列相似度 < 95%：

| 文件 | 说明 |
|---|---|
| `train.csv` / `val.csv` / `test.csv` | 每个集合正负各半（`bind` 1/0） |
| `split_summary.md` | 划分与审计摘要（跨集合抗原相似度、负样本相似度、各类计数） |

重新运行脚本还会生成 `split_units.csv`（每个 split unit 的抗原数、正样本数、所在集合）与
`split_audit.json`（完整审计：参数、每一轮验证搜索、负样本相似度）；中间产物 `derived/`
（抗原簇表、负样本池）同样由脚本 01 重新生成。二者均未提交到仓库。

### 构造方法（对应两个脚本）

1. **抗原按 50% 相似度聚类 + 跨簇重组**（脚本 01）：274 个抗原簇；对每条正样本从**不同簇**取
   供体抗原，并排除该抗体所有已知结合抗原所在的簇 → 负样本候选池 88,062 条（每正样本 3 条）。
2. **按 95% 相似度划分**（脚本 02）：抗原先聚成 721 个 split unit，整 unit 分到 train/val/test，
   因此任意跨集合抗原对都不满足 `fident ≥ 95% 且双方覆盖 ≥ 80%`，也不满足
   `一致残基/较短序列长度 ≥ 95%`（含短肽的包含关系，由 cd-hit 补齐）。
3. **抗体去重**：抗体按 90% 相似度聚簇，同一抗体簇只进入一个集合（该簇在其余集合中的行会被丢弃），
   因此最终正样本为 25,616 / 29,354 条（87.3%）。
4. **装配 1:1**：每个正样本配 1 条负样本；负样本的供体抗原必须落在同一集合内，
   且与该抗体任一已知抗原不同簇。

### 统计

| split | 行数 | 正 | 负 | 抗原 | 抗体 | split unit |
|---|---:|---:|---:|---:|---:|---:|
| train | 40,414 | 20,207 | 20,207 | 3,052 | 11,080 | 228 |
| val | 5,886 | 2,943 | 2,943 | 1,087 | 1,831 | 205 |
| test | 4,932 | 2,466 | 2,466 | 933 | 1,761 | 198 |

负样本来源：17,918 条来自 01 的跨簇候选池，7,698 条在同一集合内按同样规则采样。

### 审计结论

| 检查项 | 结果 |
|---|---|
| 跨集合抗原 `fident`（双方覆盖 ≥80%）最大值 | **0.9490**（< 0.95） |
| 跨集合抗原 `一致残基/较短序列长度` 最大值 | **0.9490**（< 0.95） |
| 违反“相似”规则的跨集合抗原对 | **0** |
| cd-hit 95% 抗原簇跨集合（全部 1,235 个簇） | **0** |
| 出现在多个集合的抗体 / 抗体簇（90%） | **0 / 0** |
| 负样本供体 vs 已知抗原 `fident` 最大值 | **0.4780** |
| 负样本供体 vs 已知抗原 `一致残基/较短序列长度` 最大值 | **0.4750** |

### 列

`row_id, split, bind, pair_id, antibody_id, heavy_chain, light_chain, cdrh3, antigen_id,
antigen_name, antigen_seq, antigen_component, antigen_unit, host_pair_id, host_row_id,
host_antigen_id, host_antigen_name, host_antigen_component, negative_source,
negative_name_match, source, literate, method`

列含义见 [`../../scripts/README.md`](../../scripts/README.md)。其中负样本行的 `antigen_*` 是
被重组进来的供体抗原，`host_*` 记录该抗体原本的（被替换掉的）抗原及其正样本行号，
便于追溯与做难例分析。
