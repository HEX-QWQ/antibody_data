#!/usr/bin/env bash
# Build the 1:1 positive/negative dataset with an antigen-separated train/val/test split.
#
#   ./build_dataset_1to1.sh            # defaults below
#   INPUT=/path/to/table.csv THREADS=16 ./build_dataset_1to1.sh
#   NEG_IDENTITY=0.5 SPLIT_IDENTITY=0.95 ./build_dataset_1to1.sh
#
# Step 1 (01_...): cluster the antigen side at $NEG_IDENTITY and build the cross-cluster
#                  negative pool.
# Step 2 (02_...): split train/val/test so that no antigen of one split is similar
#                  (>= $SPLIT_IDENTITY) to an antigen of another split, then attach one
#                  negative per positive -> exactly 1:1 per split.
#
# On Windows run it inside WSL:  wsl -e bash /mnt/c/.../antibody_data/scripts/build_dataset_1to1.sh
set -euo pipefail
cd "$(dirname "$0")"

DATA=${DATA:-../data/antibody_antigen_interaction}
INPUT=${INPUT:-$DATA/antibody_antigen_interaction.csv}
DERIVED=${DERIVED:-$DATA/derived}
OUT=${OUT:-$DATA/dataset_1to1}
THREADS=${THREADS:-$(nproc)}
NEG_IDENTITY=${NEG_IDENTITY:-0.5}
SPLIT_IDENTITY=${SPLIT_IDENTITY:-0.95}
CANDIDATES=${CANDIDATES:-3}
DONOR_STRATEGY=${DONOR_STRATEGY:-random}
ANTIBODY_DEDUP=${ANTIBODY_DEDUP:-cluster}
# Targets *before* antibody de-duplication: that step removes ~half of the val/test pairs
# (an antibody that also binds a train antigen stays in train only), so 0.7/0.15/0.15
# ends up at roughly 80/10/10 in the written files.
RATIOS=${RATIOS:-0.7,0.15,0.15}
SEED=${SEED:-20261130}

NEG_TAG=$(python3 -c "print(f'{round($NEG_IDENTITY * 100):03d}')")
SPLIT_TAG=$(python3 -c "print(f'{round($SPLIT_IDENTITY * 100):03d}')")

echo "== step 1: antigen clustering (${NEG_IDENTITY}) + cross-cluster negatives =="
python3 01_cluster_antigen_build_negatives.py \
  --input "$INPUT" --outdir "$DERIVED" --identity "$NEG_IDENTITY" --coverage "$NEG_IDENTITY" \
  --retrieval-identity "$(python3 -c "print(max(0.05, $NEG_IDENTITY - 0.05))")" \
  --candidates-per-positive "$CANDIDATES" --donor-strategy "$DONOR_STRATEGY" \
  --seed "$SEED" --threads "$THREADS"

echo "== step 2: train/val/test split (${SPLIT_IDENTITY}) + 1:1 assembly =="
python3 02_split_train_val_test.py \
  --input "$INPUT" \
  --antigen-table "$DERIVED/antigen_components_id${NEG_TAG}.csv" \
  --negatives-pool "$DERIVED/negatives_pool_id${NEG_TAG}.csv" \
  --outdir "$OUT" --identity "$SPLIT_IDENTITY" --ratios "$RATIOS" \
  --antibody-dedup "$ANTIBODY_DEDUP" --seed "$SEED" --threads "$THREADS"

echo "== done =="
echo "splits : $OUT/{train,val,test}.csv"
echo "audit  : $OUT/split_audit.json, $OUT/split_summary.md"
