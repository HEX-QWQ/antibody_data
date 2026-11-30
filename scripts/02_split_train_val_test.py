#!/usr/bin/env python3
"""02 - train/val/test split with antigen-sequence separation and 1:1 assembly.

Task
----
Split a positive antibody-antigen table into train/val/test so that

* **no antigen in one split is similar to an antigen in another split**
  (``--identity``, default 95%), and
* the three sets follow ``--ratios`` (default 0.8/0.1/0.1),

then attach negatives so that every split is exactly **1 positive : 1 negative**.

How the separation is enforced
------------------------------
1. All unique antigen sequences are compared to each other with ``mmseqs
   easy-search`` (all-vs-all).
2. Antigens are grouped into *split units*: the connected components of the
   "similar antigen" relation, using the same two criteria as script 01, here at
   the split threshold (``--identity`` / ``--coverage``):

   * ``fident >= identity`` **and** ``min(qcov, tcov) >= coverage``, or
   * ``ident_shorter = identical / length(shorter) >= identity``.

3. Whole units are assigned to train/val/test (greedy, target ratios), so no unit
   - and therefore no pair of similar antigens - can straddle two splits.
4. A second, more sensitive search verifies the assignment; any pair that still
   satisfies the similarity rule across splits is merged (repair loop) and the
   units are re-assigned.  The audit in ``split_audit.json`` reports the largest
   cross-split identity for both criteria (must stay below ``--identity``).

Negatives
---------
Negatives come from the pool built by script 01 (an antibody recombined with an
antigen from a **different** 50%-identity antigen cluster).  A pool candidate is
usable only when its donor antigen is itself assigned to the split of the
positive - otherwise the donor antigen would appear in two splits.  When a
positive has no usable pool candidate, a donor is sampled inside its split under
exactly the same rule.  Every selected negative is validated:

* donor cluster != cluster of any cognate antigen of that antibody,
* donor antigen and cognate antigen belong to the same split,
* (antibody, donor antigen) is unique in the final table.

Because the donor comes from a different 50%-identity cluster, the negative
antigen is also guaranteed not to be a near-identical fragment/domain of the
cognate antigen (see script 01); ``--audit-negatives`` re-measures this on the
final table.

Antibody leakage
----------------
Splitting by antigen alone can put one antibody into two splits (an antibody that
binds antigens from different clusters).  ``--antibody-dedup`` (default
``exact``) keeps every antibody in exactly one split - its majority split - and
drops its pairs from the other splits.  ``cluster`` does the same for antibodies
clustered at ``--antibody-identity`` (default 90%), ``none`` keeps everything and
only reports the overlap.

Outputs (in ``--outdir``)
-------------------------
``train.csv`` ``val.csv`` ``test.csv``
    final tables, 1:1 per split.
``split_units.csv``
    every split unit: split, antigens, positives, negatives.
``split_audit.json``
    parameters, counts, cross-split identity audit, negative audit, runtime.
``split_summary.md``
    human-readable version of the audit.

Usage
-----
    python3 02_split_train_val_test.py \
        --input  ../data/antibody_antigen_interaction/antibody_antigen_interaction.csv \
        --antigen-table ../data/antibody_antigen_interaction/derived/antigen_components_id050.csv \
        --negatives-pool ../data/antibody_antigen_interaction/derived/negatives_pool_id050.csv \
        --outdir ../data/antibody_antigen_interaction/dataset_1to1

Requires ``mmseqs`` (and optionally ``cd-hit`` for the antibody-leakage audit) on
``PATH``; on Windows run it inside WSL.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

MMSEQS_FORMAT = "query,target,fident,alnlen,qlen,tlen,qcov,tcov,evalue,bits"
SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR.parent / "data"
SPLITS = ("train", "val", "test")
# the source tables spell "missing value" as NA / N/A / NaN / None / "." - those are
# not sequences, so they are normalised to an empty string (heavy-only / VHH rows).
MISSING_TOKENS = {"", "NA", "N/A", "NAN", "NONE", "NULL", ".", "NIL", "-"}


# --------------------------------------------------------------------------- io
def log(msg: str = "") -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def antigen_id(seq: str) -> str:
    return "ag_" + hashlib.sha1(seq.encode()).hexdigest()[:12]


def antibody_id(heavy: str, light: str) -> str:
    return "ab_" + hashlib.sha1((heavy + "\x1f" + light).encode()).hexdigest()[:12]


def pair_id(heavy: str, light: str, antigen: str) -> str:
    return "p_" + hashlib.sha1((heavy + "\x1f" + light + "\x1f" + antigen).encode()).hexdigest()[:12]


def clean_seq(seq: str) -> str:
    if not isinstance(seq, str):
        return ""
    s = re.sub(r"\s+", "", seq).upper()
    return s.replace("-", "").replace(".", "").rstrip("*")


def norm_missing(value: str) -> str:
    """Turn the table's missing-value tokens (NA, N/A, NaN, None, ...) into ''."""
    if not isinstance(value, str):
        return ""
    v = value.strip()
    return "" if v.upper() in MISSING_TOKENS else v


def write_csv(df: pd.DataFrame, path: Path) -> None:
    tmp = path.with_name(path.name + ".tmp")
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def write_fasta(path: Path, ids, seqs) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for i, s in zip(ids, seqs):
            fh.write(f">{i}\n{s}\n")


def find_tool(name: str, flag: str, explicit: str | None, required: bool = True) -> str | None:
    if explicit:
        if not os.path.exists(explicit):
            raise SystemExit(f"{name} not found at {explicit}")
        return explicit
    found = shutil.which(name)
    if not found and required:
        raise SystemExit(
            f"'{name}' was not found on PATH. Install it (`conda install -c bioconda mmseqs2`) "
            f"or pass {flag} PATH. On Windows, run this script inside WSL.")
    return found


def read_pairs(path: Path, heavy: str, light: str, antigen: str, name: str,
               cdrh3: str) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    missing = [c for c in (heavy, antigen) if c not in df.columns]
    if missing:
        raise SystemExit(f"input table {path} has no column(s) {missing}; columns: {list(df.columns)}")
    if light and light not in df.columns:
        log(f"WARNING: no '{light}' column - treating every antibody as heavy-only")
        df[light] = ""
    for col in (name, cdrh3):
        if col not in df.columns:
            df[col] = ""
    n0 = len(df)
    for col in (heavy, light, antigen):
        df[col] = df[col].map(clean_seq)
    df[light] = df[light].map(norm_missing)
    df = df[(df[heavy] != "") & (df[antigen] != "")].copy()
    if len(df) < n0:
        log(f"dropped {n0 - len(df):,} rows with an empty heavy chain or antigen sequence")
    df[name] = df[name].map(norm_missing)
    df[cdrh3] = df[cdrh3].map(norm_missing)
    df["antibody_id"] = [antibody_id(h, l) for h, l in zip(df[heavy], df[light])]
    df["antigen_id"] = [antigen_id(s) for s in df[antigen]]
    df["pair_id"] = [pair_id(h, l, a) for h, l, a in zip(df[heavy], df[light], df[antigen])]
    n1 = len(df)
    df = df.drop_duplicates("pair_id").copy()
    if len(df) < n1:
        log(f"dropped {n1 - len(df):,} duplicate (heavy, light, antigen) rows")
    return df.reset_index(drop=True)


def load_antigen_table(path: Path, df: pd.DataFrame) -> pd.DataFrame:
    """Load the output of script 01 and check that it describes this input table."""
    if not path.exists():
        raise SystemExit(f"antigen table {path} does not exist - run 01_cluster_antigen_build_negatives.py first")
    plates = pd.read_csv(path, dtype=str, keep_default_na=False)
    need = {"antigen_id", "antigen_seq", "antigen_names", "component", "component_size"}
    missing = need - set(plates.columns)
    if missing:
        raise SystemExit(f"antigen table {path} lacks column(s) {sorted(missing)}")
    plates["n_records"] = plates.n_records.astype(int) if "n_records" in plates.columns else 0
    plates["length"] = plates.antigen_seq.str.len()
    by_id = dict(zip(plates.antigen_id, plates.antigen_seq))
    missing_ids = sorted(set(df.antigen_id) - set(by_id))
    if missing_ids:
        raise SystemExit(
            f"{len(missing_ids)} antigen(s) of the input are missing from {path} "
            f"(e.g. {missing_ids[:3]}); the antigen table was built from a different input - "
            f"re-run 01_cluster_antigen_build_negatives.py on this table")
    wrong = df.antigen_id.map(by_id) != df.antigen_seq
    if wrong.any():
        raise SystemExit(f"{int(wrong.sum())} input sequences do not hash to the antigen ids in {path}")
    return plates


# -------------------------------------------------------------------- mmseqs io
def run_mmseqs(query_fa: Path, target_fa: Path, out_m8: Path, workdir: Path, mmseqs: str,
               threads: int, retrieval_identity: float, coverage: float, max_seqs: int,
               sensitivity: float) -> dict:
    cmd = [mmseqs, "easy-search", str(query_fa), str(target_fa), str(out_m8),
           str(workdir / "mmseqs_tmp"), "--min-seq-id", f"{retrieval_identity:g}",
           "-c", f"{coverage:g}", "--cov-mode", "1", "-s", f"{sensitivity:g}",
           "--max-seqs", str(max_seqs), "-e", "10", "--threads", str(threads),
           "-v", "1", "--remove-tmp-files", "1", "--format-output", MMSEQS_FORMAT]
    log("running: " + " ".join(cmd))
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"mmseqs failed (exit {proc.returncode}):\n{proc.stderr[-4000:]}")
    elapsed = time.time() - t0
    log(f"mmseqs finished in {elapsed:.1f}s, hit file {os.path.getsize(out_m8) / 1e6:.1f} MB")
    return {"command": " ".join(cmd), "runtime_seconds": round(elapsed, 1)}


def stream_hits(m8_path: Path):
    with open(m8_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] == "\n":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            yield (parts[0], parts[1], float(parts[2]), float(parts[3]), float(parts[4]),
                   float(parts[5]), float(parts[6]), float(parts[7]))


class DSU:
    def __init__(self, n: int):
        self.parent = list(range(n))
        self.size = [1] * n

    def find(self, x: int) -> int:
        parent = self.parent
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(self, a: int, b: int) -> bool:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.size[ra] += self.size[rb]
        return True


def units_from_roots(antigen_ids: list[str], roots: list[int], prefix: str) -> dict[str, str]:
    """Map every antigen to a unit id named after the smallest antigen id of its unit."""
    members: dict[int, list[str]] = defaultdict(list)
    for a, r in zip(antigen_ids, roots):
        members[r].append(a)
    unit_of: dict[str, str] = {}
    for mem in members.values():
        uid = f"{prefix}_" + min(mem).replace("ag_", "")
        for a in mem:
            unit_of[a] = uid
    return unit_of


def parse_clstr(path: Path) -> dict[str, int]:
    """cd-hit .clstr -> {sequence id: cluster index}."""
    out: dict[str, int] = {}
    cur = -1
    with open(path) as fh:
        for line in fh:
            if line.startswith(">Cluster"):
                cur += 1
                continue
            if ">" not in line:
                continue
            token = line.split(">", 1)[1].split("...")[0]
            token = token.split(" at ")[0].strip()
            out[token] = cur
    return out


def run_cdhit(fasta: Path, prefix: Path, identity: float, threads: int,
              cd_hit: str) -> dict[str, int]:
    """Cluster one FASTA with cd-hit (identity normalised by the shorter sequence).

    cd-hit is run with a single thread on purpose: with ``-T > 1`` the greedy
    clustering order is not reproducible, which would make the whole split
    non-deterministic (observed: 892 vs 893 antibody clusters between two runs).
    `threads` is kept for a uniform signature and is intentionally not used.
    """
    word = 5 if identity >= 0.7 else (4 if identity >= 0.6 else 3)
    cmd = [cd_hit, "-i", str(fasta), "-o", str(prefix), "-c", f"{identity:g}", "-n", str(word),
           "-G", "1", "-M", "0", "-T", "1", "-d", "0"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"cd-hit failed: {proc.stderr[-2000:]}")
    path = Path(str(prefix) + ".clstr")
    if not path.exists():
        raise SystemExit(f"cd-hit produced no .clstr for {fasta}")
    return parse_clstr(path)


def build_units(plates: pd.DataFrame, m8_path: Path, identity: float, coverage: float,
                prefix: str, fasta: Path, workdir: Path, cd_hit: str | None,
                threads: int) -> tuple[dict[str, str], dict]:
    """Connected components of the antigen similarity relation -> split units.

    The graph has two kinds of edges:

    * ``mmseqs`` hits that satisfy the similarity rule (identity+coverage, or
      identity over the shorter sequence), and
    * pairs that ``cd-hit`` puts into the same cluster at the same identity.

    The cd-hit pass is important for very short antigens (peptides): mmseqs cannot
    index sequences shorter than its k-mer size, so a 6 aa peptide that is an exact
    substring of a 500 aa antigen would otherwise be missed, while cd-hit finds it.
    Merging cd-hit clusters therefore only coarsens the units, never weakens the
    separation guarantee.
    """
    ids = plates.antigen_id.tolist()
    index = {a: i for i, a in enumerate(ids)}
    dsu = DSU(len(ids))
    n_hits = n_cov = n_frag = 0
    for q, t, fident, alnlen, qlen, tlen, qcov, tcov in stream_hits(m8_path):
        n_hits += 1
        if q == t:
            continue
        i, j = index.get(q), index.get(t)
        if i is None or j is None:
            continue
        minlen = min(qlen, tlen)
        ident_shorter = min(1.0, fident * alnlen / minlen) if minlen else 0.0
        by_cov = fident >= identity and min(qcov, tcov) >= coverage
        by_frag = ident_shorter >= identity
        if by_cov or by_frag:
            dsu.union(i, j)
            n_cov += int(by_cov)
            n_frag += int(by_frag and not by_cov)
    n_cd = 0
    n_cd_clusters = 0
    cd_clusters: dict[str, int] = {}
    if cd_hit:
        cd_clusters = run_cdhit(fasta, workdir / f"antigens_cdhit{int(round(identity * 100)):03d}",
                                identity, threads, cd_hit)
        by_cluster: dict[int, list[int]] = defaultdict(list)
        for aid, cid in cd_clusters.items():
            i = index.get(aid)
            if i is not None:
                by_cluster[cid].append(i)
        n_cd_clusters = len(by_cluster)
        for members in by_cluster.values():
            for m in members[1:]:
                n_cd += int(dsu.union(members[0], m))
    roots = [dsu.find(i) for i in range(len(ids))]
    unit_of = units_from_roots(ids, roots, prefix)
    log(f"split units at {identity:.0%} identity: {len(set(unit_of.values())):,} units for "
        f"{len(ids):,} antigens ({n_cov:,} identity+coverage merges, "
        f"{n_frag:,} shorter-sequence merges, {n_cd:,} cd-hit merges in "
        f"{n_cd_clusters:,} cd-hit clusters)")
    return unit_of, {"n_hits": n_hits, "n_units_initial": len(set(unit_of.values())),
                     "n_cov_edges": n_cov, "n_frag_edges": n_frag,
                     "n_cdhit_merges": n_cd, "n_cdhit_clusters": n_cd_clusters}, cd_clusters


def assign_splits(unit_weights: dict[str, int], ratios: dict[str, float]) -> dict[str, str]:
    """Greedy longest-processing-time assignment of whole units to splits."""
    total = sum(unit_weights.values())
    remaining = {s: ratios[s] * total for s in SPLITS}
    assign: dict[str, str] = {}
    for unit, weight in sorted(unit_weights.items(), key=lambda kv: (-kv[1], kv[0])):
        split = max(SPLITS, key=lambda s: (remaining[s], -SPLITS.index(s)))
        assign[unit] = split
        remaining[split] -= weight
    return assign


def audit_cross_split(m8_path: Path, unit_of: dict[str, str], unit_split: dict[str, str],
                      identity: float, coverage: float) -> dict:
    """Largest cross-split antigen identity and number of rule violations."""
    max_cov = (0.0, None)
    max_frag = (0.0, None)
    n_pairs = n_cross = n_viol = 0
    examples = []
    for q, t, fident, alnlen, qlen, tlen, qcov, tcov in stream_hits(m8_path):
        if q == t:
            continue
        uq, ut = unit_of.get(q), unit_of.get(t)
        if uq is None or ut is None or uq == ut:
            continue
        n_pairs += 1
        if unit_split[uq] == unit_split[ut]:
            continue
        n_cross += 1
        minlen = min(qlen, tlen)
        ident_shorter = min(1.0, fident * alnlen / minlen) if minlen else 0.0
        mincov = min(qcov, tcov)
        if mincov >= coverage and fident > max_cov[0]:
            max_cov = (fident, (q, t))
        if ident_shorter > max_frag[0]:
            max_frag = (ident_shorter, (q, t))
        if (fident >= identity and mincov >= coverage) or ident_shorter >= identity:
            n_viol += 1
            if len(examples) < 20:
                examples.append({"q": q, "t": t, "fident": round(fident, 4),
                                 "qcov": round(qcov, 4), "tcov": round(tcov, 4),
                                 "ident_shorter": round(ident_shorter, 4)})
    return {"n_pairs_compared": n_pairs, "n_cross_split_pairs": n_cross,
            "n_rule_violations": n_viol, "violation_examples": examples,
            "max_fident_cov80": {"value": round(max_cov[0], 4),
                                 "pair": list(max_cov[1]) if max_cov[1] else None},
            "max_ident_shorter": {"value": round(max_frag[0], 4),
                                  "pair": list(max_frag[1]) if max_frag[1] else None}}


# ------------------------------------------------------------------ antibodies
def cdhit_clusters(df: pd.DataFrame, heavy: str, light: str, identity: float, threads: int,
                   workdir: Path, cd_hit: str) -> dict[str, str]:
    """Cluster antibodies at ``identity`` (heavy+light concatenated) -> {antibody_id: cluster}."""
    ab = df.drop_duplicates("antibody_id")[["antibody_id", heavy, light]]
    tag = f"{int(round(identity * 100)):03d}"
    fasta = workdir / f"antibodies_{tag}.fasta"
    with open(fasta, "w") as fh:
        for aid, h, l in zip(ab.antibody_id, ab[heavy], ab[light]):
            fh.write(f">{aid}\n{h}{l}\n")
    cl = run_cdhit(fasta, workdir / f"antibodies_{tag}_cdhit", identity, threads, cd_hit)
    missing = set(ab.antibody_id) - set(cl)
    if missing:
        log(f"WARNING: {len(missing):,} antibodies have no cd-hit cluster entry")
    return {a: f"abc{tag}_{cl[a]:05d}" for a in cl}


# ---------------------------------------------------------------------- negatives
def choose_negatives(positives: pd.DataFrame, pool: pd.DataFrame | None, ag_split: dict[str, str],
                     comp_of: dict[str, str], names_of: dict[str, set],
                     cognate_comps: dict[str, set], args) -> tuple[pd.DataFrame, dict]:
    """Attach one negative per positive row (the donor columns are added).

    ``cognate_comps`` must cover *every* antigen cluster of every antibody in the
    whole input table (not only the antibodies kept for this split), otherwise a
    donor could coincide with a known partner that was dropped by the antibody
    de-duplication.
    """
    split_comp_members: dict[str, dict[str, list[str]]] = {s: defaultdict(list) for s in SPLITS}
    for ant, split in ag_split.items():
        split_comp_members[split][comp_of[ant]].append(ant)
    comps_in_split = {s: sorted(d) for s, d in split_comp_members.items()}

    pool_by_host: dict[str, list[str]] = defaultdict(list)
    n_pool_split_ok = 0
    if pool is not None and len(pool):
        n_bad = 0
        for host, donor, don_comp, host_comp in zip(pool.host_pair_id, pool.donor_antigen_id,
                                                    pool.donor_component, pool.host_component):
            if comp_of.get(donor) != don_comp or don_comp == host_comp:
                n_bad += 1
                continue
            pool_by_host[host].append(donor)
        if n_bad:
            log(f"WARNING: ignored {n_bad:,} pool candidates whose donor is not in a different cluster")
        n_pool_split_ok = len(pool_by_host)
    log(f"negative pool: {len(pool) if pool is not None else 0:,} candidates for "
        f"{n_pool_split_ok:,} positives")

    rng = random.Random(args.seed)
    used: set[tuple[str, str]] = set()
    donors, sources, name_match = [], [], []
    n_pool_used = n_sampled = n_unpaired = n_retry = 0
    for ab, split, pid, host_name in zip(positives.antibody_id, positives.split, positives.pair_id,
                                         positives.antigen_name):
        banned = cognate_comps.get(ab, set())
        donor, source = None, ""
        for cand in pool_by_host.get(pid, []):
            if ag_split.get(cand) != split or comp_of.get(cand) in banned or (ab, cand) in used:
                continue
            donor, source = cand, "pool"
            break
        if donor is None:
            allowed = [c for c in comps_in_split[split] if c not in banned]
            if allowed:
                for _ in range(args.max_sampling_attempts):
                    c = rng.choice(allowed)
                    cand = rng.choice(split_comp_members[split][c])
                    if (ab, cand) in used:
                        n_retry += 1
                        continue
                    donor, source = cand, "within_split"
                    break
        if donor is None:
            n_unpaired += 1
        else:
            used.add((ab, donor))
            n_pool_used += int(source == "pool")
            n_sampled += int(source == "within_split")
        donors.append(donor or "")
        sources.append(source)
        name_match.append(int(bool(host_name) and host_name in names_of[donor]) if donor else 0)

    out = positives.copy()
    out["donor_antigen_id"] = donors
    out["negative_source"] = sources
    out["negative_name_match"] = name_match
    stats = {"n_pool_used": n_pool_used, "n_sampled_within_split": n_sampled,
             "n_unpaired": n_unpaired, "n_retry_rejections": n_retry,
             "n_unique_antibody_donor_pairs": len(used)}
    log(f"negatives: {n_pool_used:,} from the pool, {n_sampled:,} sampled within the split, "
        f"{n_unpaired:,} positives left unpaired")
    return out, stats


# --------------------------------------------------------------------------- main
def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--input", type=Path,
                    default=DATA_DIR / "antibody_antigen_interaction" / "antibody_antigen_interaction.csv")
    ap.add_argument("--antigen-table", type=Path,
                    default=DATA_DIR / "antibody_antigen_interaction" / "derived" / "antigen_components_id050.csv",
                    help="antigen cluster table written by script 01")
    ap.add_argument("--negatives-pool", type=Path,
                    default=DATA_DIR / "antibody_antigen_interaction" / "derived" / "negatives_pool_id050.csv",
                    help="negative pool written by script 01")
    ap.add_argument("--outdir", type=Path,
                    default=DATA_DIR / "antibody_antigen_interaction" / "dataset_1to1")
    ap.add_argument("--heavy-col", default="heavy_chain")
    ap.add_argument("--light-col", default="light_chain")
    ap.add_argument("--antigen-col", default="antigen_seq")
    ap.add_argument("--name-col", default="antigen_name")
    ap.add_argument("--cdrh3-col", default="cdrh3")
    ap.add_argument("--identity", type=float, default=0.95,
                    help="maximum antigen identity allowed between two splits")
    ap.add_argument("--coverage", type=float, default=0.8,
                    help="minimum alignment coverage of both sequences for the identity criterion")
    ap.add_argument("--retrieval-identity", type=float, default=0.85,
                    help="mmseqs --min-seq-id for candidate retrieval (must stay below --identity)")
    ap.add_argument("--verify-sensitivity", type=float, default=9.5,
                    help="sensitivity of the verifying search; 0 disables the verification pass")
    ap.add_argument("--ratios", default="0.8,0.1,0.1", help="train,val,test fractions")
    ap.add_argument("--antibody-dedup", choices=["exact", "cluster", "none"], default="cluster",
                    help="keep every antibody in a single split")
    ap.add_argument("--antibody-identity", type=float, default=0.9,
                    help="identity used to cluster antibodies for --antibody-dedup cluster / audit")
    ap.add_argument("--audit-antibody-clusters", dest="audit_ab", action="store_true", default=True)
    ap.add_argument("--no-audit-antibody-clusters", dest="audit_ab", action="store_false")
    ap.add_argument("--audit-negatives", dest="audit_neg", action="store_true", default=True,
                    help="re-measure donor vs cognate antigen identity on the final negatives")
    ap.add_argument("--no-audit-negatives", dest="audit_neg", action="store_false")
    ap.add_argument("--max-sampling-attempts", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261130)
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--max-seqs", type=int, default=20000)
    ap.add_argument("--mmseqs", default=None)
    ap.add_argument("--cd-hit", default=None)
    ap.add_argument("--workdir", type=Path, default=None)
    ap.add_argument("--keep-workdir", action="store_true")
    args = ap.parse_args(argv)
    args.ratios = [float(x) for x in args.ratios.split(",")]
    if len(args.ratios) != 3 or any(r <= 0 for r in args.ratios):
        ap.error("--ratios needs three positive fractions, e.g. 0.8,0.1,0.1")
    total = sum(args.ratios)
    if abs(total - 1.0) > 1e-6:
        log(f"normalising --ratios (sum {total:g} -> 1)")
        args.ratios = [r / total for r in args.ratios]
    if args.retrieval_identity >= args.identity:
        ap.error("--retrieval-identity must be smaller than --identity")
    return args


def main(argv=None) -> int:
    args = parse_args(argv)
    t_start = time.time()
    ratios = dict(zip(SPLITS, args.ratios))
    args.outdir.mkdir(parents=True, exist_ok=True)
    mmseqs = find_tool("mmseqs", "--mmseqs", args.mmseqs)
    cd_hit = find_tool("cd-hit", "--cd-hit", args.cd_hit, required=False)
    workdir = Path(args.workdir) if args.workdir else Path(tempfile.mkdtemp(prefix="agsplit_"))
    workdir.mkdir(parents=True, exist_ok=True)
    log(f"input      : {args.input}")
    log(f"output dir : {args.outdir}")
    log(f"workdir    : {workdir}")

    df = read_pairs(args.input, args.heavy_col, args.light_col, args.antigen_col,
                    args.name_col, args.cdrh3_col)
    plates = load_antigen_table(args.antigen_table, df)
    log(f"loaded {len(df):,} positive pairs | {df.antibody_id.nunique():,} antibodies | "
        f"{len(plates):,} unique antigens | {plates.component.nunique():,} antigen clusters at 50%")

    # ---------------------------------------------------------------- split units
    fasta = workdir / "antigens.fasta"
    write_fasta(fasta, plates.antigen_id, plates.antigen_seq)
    m8 = workdir / "antigens_vs_antigens.m8"
    mm_info = run_mmseqs(fasta, fasta, m8, workdir, mmseqs, args.threads,
                         args.retrieval_identity, args.coverage, args.max_seqs, 7.5)
    prefix = f"agu{int(round(args.identity * 100)):03d}"
    unit_of, unit_info, ag_cdhit_clusters = build_units(plates, m8, args.identity, args.coverage, prefix,
                                    fasta, workdir, cd_hit, args.threads)
    plates["unit"] = plates.antigen_id.map(unit_of)
    unit_members: dict[str, list[str]] = defaultdict(list)
    for _a, _u in unit_of.items():
        unit_members[_u].append(_a)

    def unit_table() -> pd.DataFrame:
        return (plates.groupby("unit")
                      .agg(n_antigens=("antigen_id", "size"),
                           n_positive_pairs=("n_records", "sum"),
                           n_components=("component", "nunique"),
                           max_antigen_length=("length", "max"))
                      .reset_index())

    agg = unit_table()
    unit_split = assign_splits(dict(zip(agg.unit, agg.n_positive_pairs.astype(int))), ratios)
    log("split targets: " + ", ".join(f"{s} {ratios[s]:.0%}" for s in SPLITS))

    # ------------------------------------------- verification search + repair loop
    verify_m8 = None
    audit = {"primary_search": mm_info, "verify_search": None, "rounds": []}
    if args.verify_sensitivity and args.verify_sensitivity > 0:
        verify_m8 = workdir / "antigens_vs_antigens_verify.m8"
        audit["verify_search"] = run_mmseqs(
            fasta, fasta, verify_m8, workdir, mmseqs, args.threads,
            max(args.identity - 0.02, args.retrieval_identity), args.coverage,
            args.max_seqs, args.verify_sensitivity)
    n_repair = 0
    for _ in range(5):
        rounds = [audit_cross_split(m8, unit_of, unit_split, args.identity, args.coverage)]
        if verify_m8 is not None:
            rounds.append(audit_cross_split(verify_m8, unit_of, unit_split, args.identity,
                                            args.coverage))
        for r in rounds:
            r["n_splits"] = len(set(unit_split.values()))
        audit["rounds"].append(rounds)
        violations = sum(r["n_rule_violations"] for r in rounds)
        if violations == 0:
            break
        # merge at the *unit* level, so the existing (mmseqs + cd-hit) units are kept
        unit_list = sorted(set(unit_of.values()))
        upos = {u: i for i, u in enumerate(unit_list)}
        udsu = DSU(len(unit_list))
        merged = 0
        for src in [m8] + ([verify_m8] if verify_m8 else []):
            for q, t, fident, alnlen, qlen, tlen, qcov, tcov in stream_hits(src):
                if q == t:
                    continue
                uq, ut = unit_of.get(q), unit_of.get(t)
                if uq is None or ut is None or unit_split[uq] == unit_split[ut]:
                    continue
                minlen = min(qlen, tlen)
                ident_shorter = min(1.0, fident * alnlen / minlen) if minlen else 0.0
                if ((fident >= args.identity and min(qcov, tcov) >= args.coverage)
                        or ident_shorter >= args.identity):
                    merged += int(udsu.union(upos[uq], upos[ut]))
        n_repair += 1
        log(f"repair round {n_repair}: {violations} cross-split violations -> {merged} unit merges")
        merged_groups: dict[int, list[str]] = defaultdict(list)
        for u in unit_list:
            merged_groups[udsu.find(upos[u])].append(u)
        unit_of = {}
        for mem in merged_groups.values():
            antigens = [a for u in mem for a in unit_members[u]]
            uid = f"{prefix}_" + min(antigens).replace("ag_", "")
            for a in antigens:
                unit_of[a] = uid
        plates["unit"] = plates.antigen_id.map(unit_of)
        unit_members = defaultdict(list)
        for a, u in unit_of.items():
            unit_members[u].append(a)
        agg = unit_table()
        unit_split = assign_splits(dict(zip(agg.unit, agg.n_positive_pairs.astype(int))), ratios)
    else:
        raise SystemExit("could not separate the antigen units after 5 repair rounds")
    audit["n_repair_rounds"] = n_repair
    if audit["verify_search"]:
        audit["verify_search"]["passed"] = all(
            r["n_rule_violations"] == 0 for rounds in audit["rounds"][-1:] for r in rounds)

    # ---------------------------------------------------------- positives -> split
    df = df.merge(plates[["antigen_id", "component", "unit"]], on="antigen_id", how="left",
                  validate="m:1")
    n_input = len(df)
    df["split"] = df.unit.map(unit_split)
    # every antigen cluster of every antibody (complete, i.e. before de-duplication)
    cognate_comps_all: dict[str, set] = defaultdict(set)
    for ab, comp in zip(df.antibody_id, df.component):
        cognate_comps_all[ab].add(comp)
    assigned = df.groupby("split").size().reindex(SPLITS, fill_value=0)
    log("positives per split before antibody dedup: "
        + ", ".join(f"{s} {int(assigned[s]):,} ({assigned[s] / len(df):.1%})" for s in SPLITS))

    # ------------------------------------------------------- antibody de-leakage
    ab_clusters = {a: a for a in df.antibody_id.unique()}
    if (args.antibody_dedup == "cluster" or args.audit_ab) and cd_hit is not None:
        ab_clusters = cdhit_clusters(df, args.heavy_col, args.light_col, args.antibody_identity,
                                     args.threads, workdir, cd_hit)
    elif args.antibody_dedup == "cluster":
        log("WARNING: cd-hit not available - antibody dedup falls back to exact antibodies")
    ab_groups = ab_clusters if args.antibody_dedup == "cluster" else {
        a: a for a in df.antibody_id.unique()}
    df["ab_group"] = df.antibody_id.map(ab_groups)
    counts = (df.groupby(["ab_group", "split"]).size().unstack(fill_value=0)
                .reindex(columns=list(SPLITS), fill_value=0))
    df["ab_primary_split"] = df.ab_group.map(counts.idxmax(axis=1))
    cross_ab = int((df.groupby("antibody_id").split.nunique() > 1).sum())
    cross_abc = int((df.groupby("ab_group").split.nunique() > 1).sum())
    before = len(df)
    if args.antibody_dedup == "none":
        log(f"antibody dedup disabled: {cross_ab:,} antibodies / {cross_abc:,} antibody clusters "
            f"appear in more than one split")
    else:
        df = df[df.split == df.ab_primary_split].copy()
        log(f"antibody dedup ({args.antibody_dedup}): kept {len(df):,}/{before:,} positives "
            f"({len(df) / before:.1%}); before dedup {cross_ab:,} antibodies / "
            f"{cross_abc:,} antibody clusters spanned splits")
    if df.empty:
        raise SystemExit("no positive pair left after antibody deduplication")
    df = df.reset_index(drop=True)

    # --------------------------------------------------------------- negatives
    pool = None
    if args.negatives_pool and Path(args.negatives_pool).exists():
        pool = pd.read_csv(args.negatives_pool, dtype=str, keep_default_na=False)
        need = {"host_pair_id", "donor_antigen_id", "donor_component", "host_component"}
        if not need.issubset(pool.columns):
            log(f"WARNING: negative pool lacks {sorted(need - set(pool.columns))} - ignoring it")
            pool = None
        else:
            missing = set(pool.donor_antigen_id) - set(plates.antigen_id)
            if missing:
                raise SystemExit(f"negative pool refers to {len(missing)} unknown antigen(s) - "
                                 f"rebuild it with 01_cluster_antigen_build_negatives.py")
    elif args.negatives_pool:
        log(f"WARNING: negative pool {args.negatives_pool} not found - sampling within splits")
    ag_split = dict(zip(plates.antigen_id, plates.unit.map(unit_split)))
    comp_of = dict(zip(plates.antigen_id, plates.component))
    names_of: dict[str, set] = {a: {n for n in names.split(";") if n}
                                for a, names in zip(plates.antigen_id, plates.antigen_names)}
    paired, neg_stats = choose_negatives(df, pool, ag_split, comp_of, names_of,
                                         cognate_comps_all, args)
    paired = paired[paired.donor_antigen_id != ""].reset_index(drop=True)
    dropped_no_neg = len(df) - len(paired)
    if dropped_no_neg:
        log(f"dropped {dropped_no_neg:,} positives for which no valid donor antigen was available")
    for col in ("source", "literate", "method"):
        if col not in paired.columns:
            paired[col] = ""

    # ------------------------------------------------------------ build tables
    ag_meta = plates.set_index("antigen_id")[["antigen_seq", "antigen_names", "component", "unit"]]

    def row_frame(sub: pd.DataFrame, bind: int) -> pd.DataFrame:
        if bind == 0:
            ant = sub.donor_antigen_id
            neg_ids = ["n_" + hashlib.sha1((ab + "\x1f" + d + "\x1f" + h).encode()).hexdigest()[:12]
                       for ab, d, h in zip(sub.antibody_id, sub.donor_antigen_id, sub.antigen_id)]
            return pd.DataFrame({
                "split": sub.split.values, "bind": bind,
                "pair_id": neg_ids,
                "antibody_id": sub.antibody_id.values,
                "heavy_chain": sub[args.heavy_col].values,
                "light_chain": sub[args.light_col].values,
                "cdrh3": sub[args.cdrh3_col].values,
                "antigen_id": ant.values,
                "antigen_name": ag_meta.antigen_names.reindex(ant).values,
                "antigen_seq": ag_meta.antigen_seq.reindex(ant).values,
                "antigen_component": ag_meta.component.reindex(ant).values,
                "antigen_unit": ag_meta.unit.reindex(ant).values,
                "host_pair_id": sub.pair_id.values,
                "host_row_id": "",
                "host_antigen_id": sub.antigen_id.values,
                "host_antigen_name": sub[args.name_col].values,
                "host_antigen_component": sub.component.values,
                "negative_source": sub.negative_source.values,
                "negative_name_match": sub.negative_name_match.values,
                "source": "constructed_negative", "literate": "", "method": "",
            })
        return pd.DataFrame({
            "split": sub.split.values, "bind": bind,
            "pair_id": sub.pair_id.values,
            "antibody_id": sub.antibody_id.values,
            "heavy_chain": sub[args.heavy_col].values,
            "light_chain": sub[args.light_col].values,
            "cdrh3": sub[args.cdrh3_col].values,
            "antigen_id": sub.antigen_id.values,
            "antigen_name": sub[args.name_col].values,
            "antigen_seq": sub[args.antigen_col].values,
            "antigen_component": sub.component.values,
            "antigen_unit": sub.unit.values,
            "host_pair_id": "", "host_row_id": "", "host_antigen_id": "",
            "host_antigen_name": "", "host_antigen_component": "",
            "negative_source": "", "negative_name_match": 0,
            "source": sub.source.values, "literate": sub.literate.values,
            "method": sub.method.values,
        })

    rng = random.Random(args.seed)
    final_parts = []
    for split in SPLITS:
        sub = paired[paired.split == split]
        pos = row_frame(sub, 1)
        order = list(range(len(pos)))
        rng.shuffle(order)
        pos = pos.iloc[order].reset_index(drop=True)
        pos.insert(0, "row_id", [f"{split}_P{i:06d}" for i in range(len(pos))])
        pid_to_row = dict(zip(pos.pair_id, pos.row_id))
        neg = row_frame(sub, 0)
        order = list(range(len(neg)))
        rng.shuffle(order)
        neg = neg.iloc[order].reset_index(drop=True)
        neg.insert(0, "row_id", [f"{split}_N{i:06d}" for i in range(len(neg))])
        neg["host_row_id"] = neg.host_pair_id.map(pid_to_row)
        if neg.host_row_id.isna().any():
            raise SystemExit("internal error: a negative has no host positive row")
        block = pd.concat([pos, neg], ignore_index=True)
        order = list(range(len(block)))
        rng.shuffle(order)
        block = block.iloc[order].reset_index(drop=True)
        block = block[["row_id"] + [c for c in block.columns if c != "row_id"]]
        final_parts.append(block)
        write_csv(block, args.outdir / f"{split}.csv")
        log(f"wrote {split}.csv: {len(block):,} rows "
            f"({int((block.bind == 1).sum()):,} pos / {int((block.bind == 0).sum()):,} neg)")
    final = pd.concat(final_parts, ignore_index=True)
    if not final.pair_id.is_unique:
        raise SystemExit("internal error: duplicate pair_id in the final table")
    if not final.row_id.is_unique:
        raise SystemExit("internal error: duplicate row_id in the final table")

    # ---------------------------------------------------------------- audits
    split_counts = {}
    for split in SPLITS:
        sub = final[final.split == split]
        split_counts[split] = {
            "rows": int(len(sub)),
            "positives": int((sub.bind == 1).sum()),
            "negatives": int((sub.bind == 0).sum()),
            "unique_antigens": int(sub.antigen_id.nunique()),
            "unique_antibodies": int(sub.antibody_id.nunique()),
            "unique_units": int(sub.antigen_unit.nunique()),
            "unique_components": int(sub.antigen_component.nunique()),
            "negatives_from_pool": int((sub.negative_source == "pool").sum()),
            "negatives_sampled_within_split": int((sub.negative_source == "within_split").sum()),
            "negative_name_match_rate": round(float(sub.loc[sub.bind == 0, "negative_name_match"]
                                                     .astype(int).mean()), 4)
            if (sub.bind == 0).any() else None,
        }
    imbalance = {s: split_counts[s]["positives"] - split_counts[s]["negatives"] for s in SPLITS}
    if any(v != 0 for v in imbalance.values()):
        log(f"WARNING: class imbalance per split {imbalance}")

    # antigen similarity over *all* antigens (stronger than only the antigens used)
    separation = audit_cross_split(m8, unit_of, unit_split, args.identity, args.coverage)
    if verify_m8 is not None:
        verify_audit = audit_cross_split(verify_m8, unit_of, unit_split, args.identity,
                                         args.coverage)
        separation["n_rule_violations"] += verify_audit["n_rule_violations"]
        separation["n_cross_split_pairs"] += verify_audit["n_cross_split_pairs"]
        separation["max_fident_cov80"]["value"] = max(separation["max_fident_cov80"]["value"],
                                                      verify_audit["max_fident_cov80"]["value"])
        separation["max_ident_shorter"]["value"] = max(separation["max_ident_shorter"]["value"],
                                                       verify_audit["max_ident_shorter"]["value"])
        separation["checked_by_verify_search"] = True
    separation.update({
        "criterion": f"fident >= {args.identity} and min(qcov,tcov) >= {args.coverage}, "
                     f"or identical/min(len) >= {args.identity}",
        "passed": separation["n_rule_violations"] == 0,
        "max_fident_cov80_below_threshold": separation["max_fident_cov80"]["value"] < args.identity,
        "max_ident_shorter_below_threshold": separation["max_ident_shorter"]["value"] < args.identity,
        "n_units": int(len(set(unit_of.values()))),
    })
    # second, independent tool: no cd-hit antigen cluster may span two splits
    if ag_cdhit_clusters:
        ag_cc = pd.DataFrame({"cluster": plates.antigen_id.map(ag_cdhit_clusters),
                              "split": plates.antigen_id.map(ag_split)})
        separation["cdhit_antigen_clusters"] = int(ag_cc.cluster.nunique())
        separation["cdhit_antigen_clusters_spanning_splits"] = int(
            (ag_cc.groupby("cluster").split.nunique() > 1).sum())
        separation["cdhit_checked"] = True

    final_ab_groups = final.antibody_id.map(ab_clusters)
    ab_leak = {
        "antibodies_total": int(final.antibody_id.nunique()),
        "antibodies_in_multiple_splits": int((final.groupby("antibody_id").split.nunique() > 1).sum()),
        "antibody_clusters_total": int(final_ab_groups.nunique()),
        "antibody_clusters_in_multiple_splits": int(
            (final.assign(ab_group=final_ab_groups).groupby("ab_group").split.nunique() > 1).sum()),
        "cluster_identity": args.antibody_identity,
        "tool": "cd-hit" if cd_hit else "not available",
    }

    # negative similarity audit on the final table
    neg_audit = None
    if args.audit_neg and (final.bind == 0).any():
        neg_rows = final[final.bind == 0]
        hmm = neg_rows.host_antigen_id.eq(neg_rows.antigen_id)
        if hmm.any():
            raise SystemExit(f"internal error: {int(hmm.sum())} negatives use the cognate antigen as donor")
        pairs = set(zip(neg_rows.host_antigen_id, neg_rows.antigen_id))
        q_ids = sorted({p[0] for p in pairs})
        t_ids = sorted({p[1] for p in pairs})
        seq_of = dict(zip(plates.antigen_id, plates.antigen_seq))
        q_fa, t_fa = workdir / "neg_host.fasta", workdir / "neg_donor.fasta"
        write_fasta(q_fa, q_ids, [seq_of[i] for i in q_ids])
        write_fasta(t_fa, t_ids, [seq_of[i] for i in t_ids])
        neg_m8 = workdir / "negatives_vs_cognate.m8"
        run_mmseqs(q_fa, t_fa, neg_m8, workdir, mmseqs, args.threads, 0.45, 0.5,
                   args.max_seqs, 7.5)
        best: dict[tuple[str, str], tuple[float, float]] = {}
        for q, t, fident, alnlen, qlen, tlen, qcov, tcov in stream_hits(neg_m8):
            if q == t or min(qcov, tcov) < 0.5:
                continue
            minlen = min(qlen, tlen)
            ident_shorter = min(1.0, fident * alnlen / minlen) if minlen else 0.0
            prev = best.get((q, t))
            if prev is None or ident_shorter > prev[1]:
                best[(q, t)] = (fident, ident_shorter)
        vals = [best[p] for p in pairs if p in best]
        fids = np.array([v[0] for v in vals]) if vals else np.array([0.0])
        frags = np.array([v[1] for v in vals]) if vals else np.array([0.0])
        neg_audit = {
            "n_unique_donor_cognate_pairs": int(len(pairs)),
            "n_pairs_with_alignment_cov50": int(len(vals)),
            "max_fident": round(float(fids.max()), 4),
            "max_ident_shorter": round(float(frags.max()), 4),
            "p99_fident": round(float(np.percentile(fids, 99)), 4),
            "n_pairs_fident_ge_05": int((fids >= 0.5).sum()),
            "n_pairs_ident_shorter_ge_05": int((frags >= 0.5).sum()),
            "criterion": "local alignment covering >=50% of both sequences; mmseqs min-seq-id 0.45",
            "passed": bool(fids.max() < 0.5 and frags.max() < 0.5),
        }
        log(f"negative audit: {len(pairs):,} unique donor/cognate pairs, max fident "
            f"{neg_audit['max_fident']:.3f}, max shorter-identity "
            f"{neg_audit['max_ident_shorter']:.3f}")

    unit_table_out = (agg.assign(split=agg.unit.map(unit_split))
                         .sort_values(["split", "n_positive_pairs"], ascending=[False, False]))
    unit_table_out.to_csv(args.outdir / "split_units.csv", index=False)

    audit_json = {
        "input": str(args.input),
        "antigen_table": str(args.antigen_table),
        "negatives_pool": str(args.negatives_pool),
        "outdir": str(args.outdir),
        "parameters": {
            "split_identity": args.identity, "split_coverage": args.coverage,
            "retrieval_identity": args.retrieval_identity,
            "verify_sensitivity": args.verify_sensitivity, "ratios": ratios,
            "antibody_dedup": args.antibody_dedup, "antibody_identity": args.antibody_identity,
            "seed": args.seed, "threads": args.threads, "mmseqs": mmseqs,
        },
        "positive_pairs": {"input": int(n_input),
                           "after_antibody_dedup": int(len(df)),
                           "dropped_without_negative": int(dropped_no_neg),
                           "kept": int(len(paired))},
        "units": {**unit_info, "n_units_final": int(len(set(unit_of.values()))),
                  "repair_rounds": n_repair,
                  "sizes_top10": [int(x) for x in agg.n_positive_pairs.sort_values(
                      ascending=False).head(10)]},
        "verification": audit,
        "split_counts": split_counts,
        "class_balance": {"rule": "1 negative per positive inside every split",
                          "imbalance": imbalance,
                          "total_rows": int(len(final)),
                          "total_positives": int((final.bind == 1).sum()),
                          "total_negatives": int((final.bind == 0).sum())},
        "antigen_separation": separation,
        "antibody_leakage": ab_leak,
        "negative_construction": {**neg_stats, **(neg_audit or {})},
        "runtime_seconds": round(time.time() - t_start, 1),
    }
    with open(args.outdir / "split_audit.json", "w", encoding="utf-8") as fh:
        json.dump(audit_json, fh, indent=2, ensure_ascii=False)

    ab_req = (f"0 (cd-hit {args.antibody_identity:.0%})" if args.antibody_dedup == "cluster"
              else ("0" if args.antibody_dedup == "exact" else "informational"))
    lines = ["# train/val/test split", "",
             f"* input: `{args.input}`",
             f"* antigen clusters (50%): `{args.antigen_table}`",
             f"* negative pool: `{args.negatives_pool}`", "",
             "## Antigen separation", "",
             f"criterion: `{separation['criterion']}`", "",
             "| quantity | value | requirement |",
             "|---|---:|---|",
             f"| max cross-split fident (both coverages >= {args.coverage}) | "
             f"{separation['max_fident_cov80']['value']:.4f} | < {args.identity} "
             f"({'OK' if separation['max_fident_cov80_below_threshold'] else 'FAILED'}) |",
             f"| max cross-split identical/min(len) | {separation['max_ident_shorter']['value']:.4f} "
             f"| < {args.identity} "
             f"({'OK' if separation['max_ident_shorter_below_threshold'] else 'FAILED'}) |",
             f"| rule violations across splits | {separation['n_rule_violations']} | 0 |",
             f"| antibodies in >1 split | {ab_leak['antibodies_in_multiple_splits']} | {ab_req} |",
             f"| antibody clusters in >1 split | {ab_leak['antibody_clusters_in_multiple_splits']} "
             f"| {ab_req} |"]
    if separation.get("cdhit_checked"):
        lines.append(f"| cd-hit antigen clusters in >1 split "
                     f"(of {separation['cdhit_antigen_clusters']:,}) "
                     f"| {separation['cdhit_antigen_clusters_spanning_splits']} | 0 |")
    lines.append("")
    if neg_audit:
        lines += ["## Negative construction", "",
                  f"* unique donor/cognate antigen pairs: {neg_audit['n_unique_donor_cognate_pairs']:,}",
                  f"* max donor/cognate `fident`: {neg_audit['max_fident']:.4f}",
                  f"* max donor/cognate `identical/min(len)`: {neg_audit['max_ident_shorter']:.4f}",
                  f"* pairs with >=50% identity over >=50% of both: "
                  f"{neg_audit['n_pairs_fident_ge_05']}", ""]
    lines += ["## Counts", "",
              "| split | rows | positives | negatives | antigens | antibodies | units |",
              "|---|---:|---:|---:|---:|---:|---:|"]
    for split in SPLITS:
        c = split_counts[split]
        lines.append(f"| {split} | {c['rows']:,} | {c['positives']:,} | {c['negatives']:,} | "
                     f"{c['unique_antigens']:,} | {c['unique_antibodies']:,} | {c['unique_units']:,} |")
    lines += ["", f"Positives kept: {len(paired):,} "
                  f"(dropped {dropped_no_neg:,} without a valid negative)."]
    (args.outdir / "split_summary.md").write_text("\n".join(lines), encoding="utf-8")

    log("summary")
    for split in SPLITS:
        c = split_counts[split]
        log(f"  {split:<5}: {c['rows']:,} rows = {c['positives']:,} pos + {c['negatives']:,} neg | "
            f"{c['unique_antigens']:,} antigens | {c['unique_antibodies']:,} antibodies")
    log(f"  antigen separation: max fident {separation['max_fident_cov80']['value']:.4f}, "
        f"max identical/min(len) {separation['max_ident_shorter']['value']:.4f}, "
        f"violations {separation['n_rule_violations']}")
    log(f"wrote {args.outdir}")

    if args.keep_workdir:
        log(f"kept workdir {workdir}")
    else:
        shutil.rmtree(workdir, ignore_errors=True)
    log(f"done in {time.time() - t_start:.1f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
