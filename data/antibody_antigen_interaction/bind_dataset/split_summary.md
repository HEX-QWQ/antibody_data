# train/val/test split

* input: `../data/antibody_antigen_interaction/antibody_antigen_interaction.csv`
* antigen clusters (50%): `../data/antibody_antigen_interaction/derived/antigen_components_id050.csv`
* negative pool: `../data/antibody_antigen_interaction/derived/negatives_pool_id050.csv`

## Antigen separation

criterion: `fident >= 0.95 and min(qcov,tcov) >= 0.8, or identical/min(len) >= 0.95`

| quantity | value | requirement |
|---|---:|---|
| max cross-split fident (both coverages >= 0.8) | 0.9490 | < 0.95 (OK) |
| max cross-split identical/min(len) | 0.9490 | < 0.95 (OK) |
| rule violations across splits | 0 | 0 |
| antibodies in >1 split | 0 | 0 (cd-hit 90%) |
| antibody clusters in >1 split | 0 | 0 (cd-hit 90%) |
| cd-hit antigen clusters in >1 split (of 1,235) | 0 | 0 |

## Negative construction

* unique donor/cognate antigen pairs: 15,139
* max donor/cognate `fident`: 0.4780
* max donor/cognate `identical/min(len)`: 0.4750
* pairs with >=50% identity over >=50% of both: 0

## Counts

| split | rows | positives | negatives | antigens | antibodies | units |
|---|---:|---:|---:|---:|---:|---:|
| train | 40,414 | 20,207 | 20,207 | 3,052 | 11,080 | 228 |
| val | 5,886 | 2,943 | 2,943 | 1,087 | 1,831 | 205 |
| test | 4,932 | 2,466 | 2,466 | 933 | 1,761 | 198 |

Positives kept: 25,616 (dropped 0 without a valid negative).