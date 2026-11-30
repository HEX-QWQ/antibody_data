#!/usr/bin/env python3
"""01 - antigen-side clustering and cross-cluster negative-sample construction.

Task
----
Given a table of experimentally supported antibody-antigen pairs (positives only),
this script

1. clusters the **antigen side** with an all-vs-all sequence comparison
   (``mmseqs easy-search``), and
2. builds negative samples by **recombining antibodies with antigens taken from a
   different antigen cluster** (the rule used by the ``antibody_antigen_interaction``
   dataset, see its README: cluster antigens at 50% identity, then recombine
   antigens and antibodies from different clusters).

Similarity / cluster definition
-------------------------------
Every reported alignment contributes three numbers (all computed by mmseqs):

``fident``          identical residues / alignment length
``qcov`` / ``tcov`` coverage of the query / target by the alignment
``ident_shorter``   identical residues / length of the **shorter** sequence

Two antigens belong to the same cluster when at least one of the two criteria
below holds (``--identity`` / ``--coverage``):

* ``fident >= identity`` **and** ``min(qcov, tcov) >= coverage``
  (a real alignment covering a large part of both sequences), or
* ``ident_shorter >= identity``
  (fragment / containment case: the shorter sequence is mostly identical to a
  region of the longer one).

Clusters are the connected components of that relation, so the relation is
closed transitively.  Any two antigens from *different* clusters are therefore
guaranteed not to satisfy either criterion (up to mmseqs recall, controlled by
``--retrieval-identity``).  That is what makes a cross-cluster
antibody/antigen recombination a genuine negative: the donor antigen is neither
identical nor a near-identical fragment/domain of the cognate antigen.

A candidate negative is rejected when the donor antigen could still be a known
partner of the antibody: the clusters of *every* cognate antigen of the antibody
are excluded, not only the cluster of the current pair.

Outputs (in ``--outdir``)
-------------------------
``antigen_components_id<N>.csv``
    one row per unique antigen sequence: sequence, names, cluster assignment,
    cluster size and cluster representative.
``negatives_pool_id<N>.csv``
    ``--candidates-per-positive`` negative candidates per positive pair, label
    ``bind=0``.  This is a *pool*: the split script (``02_...``) keeps one
    candidate per positive, so the negative's own antigen ends up in the same
    split as the pair (a hard requirement: splits must not share antigens).
``cluster_stats.json``
    parameters, cluster statistics and pool statistics.

Usage
-----
    python3 01_cluster_antigen_build_negatives.py \
        --input ../data/antibody_antigen_interaction/antibody_antigen_interaction.csv \
        --outdir ../data/antibody_antigen_interaction/derived

Requires ``mmseqs`` (>= 13) on ``PATH`` or via ``--mmseqs``.  The script is plain
Python 3 + numpy/pandas (no Biopython); on Windows run it inside WSL, where
``mmseqs`` lives.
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

import pandas as pd

MMSEQS_FORMAT = "query,target,fident,alnlen,qlen,tlen,qcov,tcov,evalue,bits"
SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR.parent / "data"
# the source tables spell "missing value" as NA / N/A / NaN / None / "." - those are
# *not* sequences, so they are normalised to an empty string (heavy-only / VHH rows).
MISSING_TOKENS = {"", "NA", "N/A", "NAN", "NONE", "NULL", ".", "NIL", "-"}


# --------------------------------------------------------------------------- io
def log(msg: str = "") -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def antigen_id(seq: str) -> str:
    """Stable id of an antigen sequence (12 hex chars of its sha1)."""
    return "ag_" + hashlib.sha1(seq.encode()).hexdigest()[:12]


def antibody_id(heavy: str, light: str) -> str:
    """Stable id of an antibody; heavy-only / VHH chains have an empty light chain."""
    return "ab_" + hashlib.sha1((heavy + "\x1f" + light).encode()).hexdigest()[:12]


def pair_id(heavy: str, light: str, antigen: str) -> str:
    """Stable id of an antibody-antigen pair."""
    return "p_" + hashlib.sha1((heavy + "\x1f" + light + "\x1f" + antigen).encode()).hexdigest()[:12]


def clean_seq(seq: str) -> str:
    """Uppercase; remove whitespace, alignment gaps and a trailing stop codon."""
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
    """Write a CSV atomically (a crashed run never leaves a half-written table)."""
    tmp = path.with_name(path.name + ".tmp")
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def read_pairs(path: Path, heavy: str, light: str, antigen: str, name: str,
               cdrh3: str) -> pd.DataFrame:
    """Read the positive-pair table and attach stable ids.

    Everything is read as strings (``keep_default_na=False``) so sequences and
    names are never silently turned into floats.
    """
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
            f"'{name}' was not found on PATH. Install it (mmseqs2 / cd-hit are both on bioconda) "
            f"or pass {flag} PATH. On Windows, run this script inside WSL, where the tools live.")
    return found


# -------------------------------------------------------------------- clustering
class DSU:
    """Union-find over integer node ids: union by size, path halving."""

    def __init__(self, n: int):
        self.parent = list(range(n))
        self.size = [1] * n
        self.n_unions = 0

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
        self.n_unions += 1
        return True


def run_mmseqs(fasta: Path, workdir: Path, out_m8: Path, mmseqs: str, threads: int,
               retrieval_identity: float, coverage: float, max_seqs: int) -> dict:
    """All-vs-all search of the antigen FASTA with mmseqs easy-search.

    ``--cov-mode 1 -c coverage`` keeps every alignment covering at least
    ``coverage`` of the *target*.  Every sequence is also used as a query, so the
    hit list is a superset of the alignments needed by both cluster criteria.
    """
    cmd = [mmseqs, "easy-search", str(fasta), str(fasta), str(out_m8),
           str(workdir / "mmseqs_tmp"), "--min-seq-id", f"{retrieval_identity:g}",
           "-c", f"{coverage:g}", "--cov-mode", "1", "-s", "7.5",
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
    """Yield (q, t, fident, alnlen, qlen, tlen, qcov, tcov) for every reported hit."""
    with open(m8_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] == "\n":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            yield (parts[0], parts[1], float(parts[2]), float(parts[3]), float(parts[4]),
                   float(parts[5]), float(parts[6]), float(parts[7]))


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
    clustering order is not reproducible, which would make the whole dataset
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


def cluster_antigens(antigen_ids: list[str], m8_path: Path, identity: float, coverage: float,
                     fasta: Path | None = None, workdir: Path | None = None,
                     cd_hit: str | None = None, threads: int = 1) -> tuple[list[int], dict]:
    """Connected components of the antigen similarity relation (module docstring).

    When ``cd_hit`` is available its clusters at the same identity are merged in as
    well: mmseqs cannot index sequences shorter than its k-mer size, so a very short
    peptide that is an exact substring of a long antigen is invisible to it while
    cd-hit finds the pair.  cd-hit's identity is identical/length(shorter), i.e. the
    same fragment criterion used above, so this only makes the clusters stricter.
    """
    index = {a: i for i, a in enumerate(antigen_ids)}
    dsu = DSU(len(antigen_ids))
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
    n_cd = n_cd_clusters = 0
    if cd_hit and fasta is not None and workdir is not None:
        cl = run_cdhit(fasta, workdir / f"antigens_cdhit{int(round(identity * 100)):03d}",
                       identity, threads, cd_hit)
        by_cluster: dict[int, list[int]] = defaultdict(list)
        for aid, cid in cl.items():
            i = index.get(aid)
            if i is not None:
                by_cluster[cid].append(i)
        n_cd_clusters = len(by_cluster)
        for members in by_cluster.values():
            for m in members[1:]:
                n_cd += int(dsu.union(members[0], m))
    roots = [dsu.find(i) for i in range(len(antigen_ids))]
    log(f"clustering: {n_hits:,} mmseqs hits, {dsu.n_unions:,} merges "
        f"({n_cov:,} by identity+coverage, {n_frag:,} by shorter-sequence identity, "
        f"{n_cd:,} by cd-hit in {n_cd_clusters:,} cd-hit clusters)")
    return roots, {"n_hits": n_hits, "n_unions": dsu.n_unions,
                   "n_cov_edges": n_cov, "n_frag_edges": n_frag,
                   "n_cdhit_clusters": n_cd_clusters, "n_cdhit_merges": n_cd}


# ---------------------------------------------------------------- negative pool
def build_pool(df: pd.DataFrame, comp_members: dict[str, list[str]],
               comp_names: dict[str, dict[str, list[str]]], names_of: dict[str, set],
               candidates: int, strategy: str, seed: int) -> pd.DataFrame:
    """Recombine every antibody with antigens taken from a different cluster."""
    components = sorted(comp_members)
    log(f"negative pool: {len(components):,} antigen clusters can act as donor sources")

    # every cluster containing a known partner of an antibody is forbidden for it
    per_ab = df.groupby("antibody_id").component.unique()
    ab_banned = {ab: set(comps) for ab, comps in zip(per_ab.index, per_ab.tolist())}

    rng = random.Random(seed)
    rows = []
    n_short = 0
    for ab, host_ant, host_name, host_pair, host_comp in zip(
            df.antibody_id, df.antigen_id, df.antigen_name, df.pair_id, df.component):
        banned = ab_banned.get(ab, set())
        allowed = [c for c in components if c not in banned]
        if not allowed:
            continue
        picks: list[tuple[str, str]] = []
        if strategy == "same_name_first" and host_name:
            same = [c for c in allowed if host_name in comp_names[c]]
            other = [c for c in allowed if host_name not in comp_names[c]]
            rng.shuffle(same)
            rng.shuffle(other)
            take_same = min(len(same), (candidates + 1) // 2)
            picks = [(c, "same_name") for c in same[:take_same]]
            rest = other + same[take_same:]
            rng.shuffle(rest)
            picks += [(c, "random") for c in rest[:candidates - len(picks)]]
        else:
            picks = [(c, "random") for c in rng.sample(allowed, min(candidates, len(allowed)))]
        if len(picks) < candidates:
            n_short += 1
        for comp, tag in picks:
            if tag == "same_name" and host_name in comp_names[comp]:
                donor = rng.choice(comp_names[comp][host_name])
            else:
                donor = rng.choice(comp_members[comp])
                tag = "random"
            rows.append((host_pair, ab, host_ant, host_comp, donor, comp,
                         int(bool(host_name) and host_name in names_of[donor]), tag))
    pool = pd.DataFrame(rows, columns=["host_pair_id", "antibody_id", "host_antigen_id",
                                       "host_component", "donor_antigen_id", "donor_component",
                                       "donor_name_match", "strategy"])
    pool.insert(0, "pool_id", [f"n_{i:07d}" for i in range(len(pool))])
    pool["bind"] = 0
    pool = pool[["pool_id", "host_pair_id", "antibody_id", "host_antigen_id", "host_component",
                 "donor_antigen_id", "donor_component", "donor_name_match", "strategy", "bind"]]
    log(f"negative pool: {len(pool):,} candidates for {len(df):,} positives "
        f"({len(pool) / max(len(df), 1):.2f} per positive); "
        f"{pool.donor_name_match.mean():.1%} of donors share the antigen name; "
        f"{n_short:,} positives received fewer than {candidates} candidates")
    return pool


# --------------------------------------------------------------------------- main
def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--input", type=Path,
                    default=DATA_DIR / "antibody_antigen_interaction" / "antibody_antigen_interaction.csv",
                    help="positive antibody-antigen pair table (csv)")
    ap.add_argument("--outdir", type=Path,
                    default=DATA_DIR / "antibody_antigen_interaction" / "derived",
                    help="output directory for antigen clusters and the negative pool")
    ap.add_argument("--heavy-col", default="heavy_chain")
    ap.add_argument("--light-col", default="light_chain", help="empty for heavy-only / VHH")
    ap.add_argument("--antigen-col", default="antigen_seq")
    ap.add_argument("--name-col", default="antigen_name")
    ap.add_argument("--cdrh3-col", default="cdrh3")
    ap.add_argument("--identity", type=float, default=0.5,
                    help="antigen identity threshold defining a cluster; negatives are "
                         "recombined between different clusters")
    ap.add_argument("--coverage", type=float, default=0.5,
                    help="minimum alignment coverage of both sequences for the identity criterion")
    ap.add_argument("--retrieval-identity", type=float, default=0.45,
                    help="mmseqs --min-seq-id for candidate retrieval; must stay below --identity")
    ap.add_argument("--candidates-per-positive", type=int, default=3,
                    help="negative candidates generated per positive pair")
    ap.add_argument("--donor-strategy", choices=["random", "same_name_first"], default="random",
                    help="'same_name_first' prefers donors sharing the antigen name "
                         "(harder negatives) and falls back to random clusters")
    ap.add_argument("--seed", type=int, default=20261130)
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--max-seqs", type=int, default=20000)
    ap.add_argument("--mmseqs", default=None, help="path to the mmseqs binary")
    ap.add_argument("--cd-hit", default=None,
                    help="path to the cd-hit binary (complements mmseqs for very short "
                         "antigens); pass 'none' to disable")
    ap.add_argument("--workdir", type=Path, default=None,
                    help="scratch directory (default: a fresh temporary directory)")
    ap.add_argument("--keep-workdir", action="store_true")
    args = ap.parse_args(argv)
    if args.retrieval_identity >= args.identity:
        ap.error("--retrieval-identity must be smaller than --identity")
    return args


def main(argv=None) -> int:
    args = parse_args(argv)
    t_start = time.time()
    args.outdir.mkdir(parents=True, exist_ok=True)
    mmseqs = find_tool("mmseqs", "--mmseqs", args.mmseqs)
    cd_hit = None
    if args.cd_hit is None:
        cd_hit = find_tool("cd-hit", "--cd-hit", None, required=False)
    elif str(args.cd_hit).lower() != "none":
        cd_hit = find_tool("cd-hit", "--cd-hit", args.cd_hit, required=False)
    if cd_hit is None:
        log("WARNING: cd-hit not available - very short antigens (< ~10 aa) cannot be clustered")
    workdir = Path(args.workdir) if args.workdir else Path(tempfile.mkdtemp(prefix="agcluster_"))
    workdir.mkdir(parents=True, exist_ok=True)
    log(f"input      : {args.input}")
    log(f"output dir : {args.outdir}")
    log(f"workdir    : {workdir}")

    df = read_pairs(args.input, args.heavy_col, args.light_col, args.antigen_col,
                    args.name_col, args.cdrh3_col)
    log(f"loaded {len(df):,} positive pairs | {df.antibody_id.nunique():,} antibodies | "
        f"{df.antigen_id.nunique():,} unique antigen sequences")

    # ---- unique antigens, deterministic order
    plates = (df.groupby("antigen_id")
                .agg(antigen_seq=("antigen_seq", "first"),
                     names=("antigen_name", lambda s: sorted({x for x in s if x})),
                     n_records=("pair_id", "size"))
                .reset_index()
                .sort_values("antigen_id")
                .reset_index(drop=True))
    plates["antigen_names"] = [";".join(n) for n in plates.names]
    plates["length"] = plates.antigen_seq.str.len()
    plates = plates.drop(columns=["names"])
    log(f"unique antigens: {len(plates):,} | length {int(plates.length.min())}-"
        f"{int(plates.length.max())} aa, median {int(plates.length.median())} | "
        f"{int((plates.length < 20).sum())} shorter than 20 aa")

    # ---- clustering
    fasta = workdir / "antigens.fasta"
    write_fasta(fasta, plates.antigen_id, plates.antigen_seq)
    m8 = workdir / "antigens_vs_antigens.m8"
    mm_info = run_mmseqs(fasta, workdir, m8, mmseqs, args.threads, args.retrieval_identity,
                         args.coverage, args.max_seqs)
    roots, clu_info = cluster_antigens(plates.antigen_id.tolist(), m8, args.identity,
                                       args.coverage, fasta, workdir, cd_hit, args.threads)

    # ---- rank clusters by number of pairs, representative = most frequent / longest antigen
    groups: dict[int, list[int]] = defaultdict(list)
    for i, r in enumerate(roots):
        groups[r].append(i)
    order = sorted(groups.values(),
                   key=lambda ix: (-int(plates.n_records[ix].sum()),
                                   -int(plates.length[ix].max()),
                                   min(plates.antigen_id[k] for k in ix)))
    prefix = f"agc{int(round(args.identity * 100)):03d}"
    comp_of: dict[str, str] = {}
    comp_rank: dict[str, int] = {}
    comp_repr: dict[str, str] = {}
    comp_size: dict[str, int] = {}
    for rank, ix in enumerate(order, start=1):
        cid = f"{prefix}_{rank:04d}"
        rep = sorted(ix, key=lambda k: (-int(plates.n_records[k]), -int(plates.length[k]),
                                        plates.antigen_id[k]))[0]
        for k in ix:
            comp_of[plates.antigen_id[k]] = cid
        comp_rank[cid] = rank
        comp_size[cid] = len(ix)
        comp_repr[cid] = plates.antigen_id[rep]
    plates["component"] = plates.antigen_id.map(comp_of)
    plates["component_rank"] = plates.component.map(comp_rank)
    plates["component_size"] = plates.component.map(comp_size)
    plates["representative_antigen_id"] = plates.component.map(comp_repr)
    plates["is_component_representative"] = plates.antigen_id == plates.representative_antigen_id
    rows_per_comp = plates.groupby("component").n_records.sum().sort_values(ascending=False)
    log(f"antigen clusters at {args.identity:.0%} identity: {len(order):,} clusters | "
        f"largest {max(comp_size.values()):,} antigens | "
        f"{sum(1 for v in comp_size.values() if v == 1):,} singletons | "
        f"pairs in largest cluster {int(rows_per_comp.iloc[0]):,}")

    out_table = args.outdir / f"antigen_components_id{int(round(args.identity * 100)):03d}.csv"
    plate_cols = ["antigen_id", "antigen_seq", "antigen_names", "n_records", "length", "component",
                  "component_rank", "component_size", "representative_antigen_id",
                  "is_component_representative"]
    write_csv(plates[plate_cols], out_table)
    log(f"wrote {out_table}")

    # ---- negative pool
    df = df.merge(plates[["antigen_id", "component"]], on="antigen_id", how="left", validate="m:1")
    if df.component.isna().any():
        raise SystemExit("internal error: an antigen was left without a cluster")
    comp_members: dict[str, list[str]] = defaultdict(list)
    comp_names: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    names_of: dict[str, set] = {}
    for ant, comp, names in zip(plates.antigen_id, plates.component, plates.antigen_names):
        comp_members[comp].append(ant)
        name_set = {nm for nm in names.split(";") if nm}
        names_of[ant] = name_set
        for nm in name_set:
            comp_names[comp][nm].append(ant)
    pool = build_pool(df, comp_members, comp_names, names_of, args.candidates_per_positive,
                      args.donor_strategy, args.seed)
    if pool.empty:
        raise SystemExit("no negative candidate could be built (fewer than two antigen clusters?)")
    pool_path = args.outdir / f"negatives_pool_id{int(round(args.identity * 100)):03d}.csv"
    write_csv(pool, pool_path)
    log(f"wrote {pool_path}")

    # ---- stats
    per_pos = pool.groupby("host_pair_id").size()
    stats = {
        "input": str(args.input),
        "parameters": {
            "identity": args.identity, "coverage": args.coverage,
            "retrieval_identity": args.retrieval_identity,
            "cluster_rule": "connected components of [(fident>=identity and min(qcov,tcov)>=coverage)"
                            " or (ident_shorter>=identity)]",
            "candidates_per_positive": args.candidates_per_positive,
            "donor_strategy": args.donor_strategy, "seed": args.seed, "threads": args.threads,
            "mmseqs": mmseqs, "mmseqs_command": mm_info["command"],
            "cd_hit": cd_hit, "cd_hit_enabled": bool(cd_hit),
        },
        "pairs": {"n_positive_pairs": int(len(df)),
                  "n_antibodies": int(df.antibody_id.nunique()),
                  "n_antigens": int(len(plates))},
        "clustering": {**clu_info,
                       "n_components": int(len(order)),
                       "largest_component_antigens": int(max(comp_size.values())),
                       "singleton_components": int(sum(1 for v in comp_size.values() if v == 1)),
                       "component_pairs_top10": [int(x) for x in rows_per_comp.head(10).tolist()]},
        "negatives": {"n_candidates": int(len(pool)),
                      "candidates_per_positive_mean": round(float(per_pos.mean()), 3),
                      "positives_with_at_least_one_candidate": int(per_pos.size),
                      "positives_without_candidate": int(len(df) - per_pos.size),
                      "donor_name_match_rate": round(float(pool.donor_name_match.mean()), 4),
                      "n_donor_components": int(pool.donor_component.nunique()),
                      "donor_component_top10": pool.donor_component.value_counts().head(10).to_dict()},
        "runtime_seconds": round(time.time() - t_start, 1),
    }
    stats_path = args.outdir / "cluster_stats.json"
    with open(stats_path, "w", encoding="utf-8") as fh:
        json.dump(stats, fh, indent=2, ensure_ascii=False)
    log(f"wrote {stats_path}")

    log("summary")
    log(f"  antigen clusters            : {stats['clustering']['n_components']:,}")
    log(f"  largest cluster             : {stats['clustering']['largest_component_antigens']:,} antigens")
    log(f"  negative candidates         : {stats['negatives']['n_candidates']:,}")
    log(f"  positives with >=1 negative : {stats['negatives']['positives_with_at_least_one_candidate']:,}"
        f" / {stats['pairs']['n_positive_pairs']:,}")

    if args.keep_workdir:
        log(f"kept workdir {workdir}")
    else:
        shutil.rmtree(workdir, ignore_errors=True)
    log(f"done in {stats['runtime_seconds']}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
