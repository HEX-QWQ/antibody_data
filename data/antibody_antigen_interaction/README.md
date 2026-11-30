# antibody_antigen_interaction

从公开数据库中挖掘到的抗原-抗体配对数据（Fv：轻链 + 重链）。每条记录都是文献或结构实验证实的**结合配对**，因此没有 `bind` 标签列，可视为全正样本。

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

- 记录数 **29,354**，来源组合 **200** 种
- `(light_chain, heavy_chain, antigen_seq)` 组合全部唯一，无跨行重复记录
- 主要来源组合：`CoV-AbDab;CoVEpiAb;MAAD;MAGE` 7,660 条、`MAGE` 4,118 条、`SAAINT;SabDab` 2,534 条、`AAACDB;SAAINT;SabDab` 1,500 条
- `method` 列有 2,266 行为空（原始数据缺失），其余列无空值

## 过滤口径

原始整合表共 428,113 条记录，`source` 字段记录该记录命中了哪些数据库。本表**剔除来源完全限于 PAD / ASD 的记录**：

| 删除类别 | 条数 |
|---|---|
| 仅 PAD | 275,215 |
| 仅 ASD | 84,206 |
| 同时出现在 PAD 与 ASD、无其他数据库 | 39,338 |
| **合计删除** | **398,759** |

判定规则：只要记录还出现在 PAD/ASD 之外的任一数据库（SAbDab、MAGE、PLAbDab 等），就保留；仅当来源集合非空且完全落在 `{PAD, ASD}` 内时删除。

## 许可

由公开数据库整合而来，使用请遵循各原始数据库（PAD、ASD、SAbDab、SAAINT、AAACDB、NAS、MAGE、MAAD、CoV-AbDab、CoVEpiAb、PLAbDab、HA_Abs、EBOVAbDab、AbCov、CATNAP、TheraSabDab 等）的使用条款。
