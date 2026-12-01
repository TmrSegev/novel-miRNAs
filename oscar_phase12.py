#!/usr/bin/env python3
"""Phase 12 — genome gene context + Oscar primary false-positive filters (nematodes).

Reads Ziv sheet (A) Unfiltered, adds same-strand genome-GFF columns, applies
filters 0–7 sequentially, writes final_candidates_v2.xlsx with (A) Unfiltered
and Filtered sheets. Hofstenia is out of scope.
"""

from __future__ import annotations

import argparse
import bisect
import os
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from pipeline_config import (
    PHASE12_FILTERED_SHEET,
    PHASE12_INPUT_SHEET,
    get_species_config,
)

GENE_COLS = [
    "miRNA_type",
    "Host_gene",
    "Upstream_gene",
    "Downstream_gene",
    "Other_gene_overlap",
    "Other_gene_type",
    "Other_gene_ID",
]

FILTER_ORDER = [
    ("Star0", "star0"),
    ("No_structure", "no_structure"),
    ("Mature_bp", "mature_bp"),
    ("No_hairpin", "no_hairpin"),
    ("artificial", "artificial"),
    ("In-cluster-ratio", "in_cluster"),
    ("Read-count-total", "read_total"),
    ("Read-count-each", "read_each"),
]

CODING_BIOTYPES = {
    "protein_coding",
    "protein-coding",
    "protein_coding_gene",
}
# Plan: exonic = CDS or UTR. Do NOT load exon (WormBase exons explode RAM).
EXONIC_TYPES = {
    "CDS",
    "cds",
    "five_prime_UTR",
    "three_prime_UTR",
    "five_prime_utr",
    "three_prime_utr",
    "UTR",
}
OTHER_TYPES = {
    "tRNA",
    "snoRNA",
    "snRNA",
    "rRNA",
    "lncRNA",
    "lincRNA",
    "ncRNA",
    "pseudogene",
    "piRNA",
    "scRNA",
    "srpRNA",
    "RNase_P_RNA",
    "RNase_MRP_RNA",
    "antisense_RNA",
    "transcript",
}
OTHER_BIOTYPES = {
    "trna",
    "snorna",
    "snrna",
    "rrna",
    "lncrna",
    "lincrna",
    "ncrna",
    "pseudogene",
    "pirna",
    "scrna",
    "antisense",
    "antisense_rna",
}
MAX_ARTIFICIAL_GAP = 100

# Interval records: (start, end, label[, ftype])
GeneRec = Tuple[int, int, str]
ExonicRec = Tuple[int, int]
OtherRec = Tuple[int, int, str, str]


def parse_attrs(attr_field: str) -> Dict[str, str]:
    out = {}
    for part in attr_field.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip().strip('"')
    return out


def gene_label(attrs: Dict[str, str]) -> str:
    gid = attrs.get("ID") or attrs.get("gene_id") or attrs.get("Name") or "NA"
    gname = attrs.get("Name") or attrs.get("gene") or attrs.get("gene_name") or ""
    if gname and gname != gid:
        return f"{gid}|{gname}"
    return str(gid)


def _merge_intervals(intervals: List[ExonicRec]) -> List[ExonicRec]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [intervals[0]]
    for s, e in intervals[1:]:
        ps, pe = merged[-1]
        if s <= pe + 1:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


class GenomeAnnotator:
    """Same-strand gene / other-feature annotation from a WormBase-style GFF3.

    Memory-light: gene + CDS/UTR + selected ncRNA only (no exon / mRNA flood).
    """

    def __init__(self, gff_path: str):
        self.genes: Dict[Tuple[str, str], List[GeneRec]] = defaultdict(list)
        self.exonic: Dict[Tuple[str, str], List[ExonicRec]] = defaultdict(list)
        self.other: Dict[Tuple[str, str], List[OtherRec]] = defaultdict(list)
        self.genes_by_chrom: Dict[str, List[GeneRec]] = defaultdict(list)
        self._load(gff_path)

    def _load(self, path: str) -> None:
        n_gene = n_exonic = n_other = n_lines = 0
        print(f"Loading annotation GFF (lean parse): {path}", flush=True)
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                n_lines += 1
                if n_lines % 2_000_000 == 0:
                    print(
                        f"  … {n_lines:,} lines "
                        f"(genes={n_gene:,}, CDS/UTR={n_exonic:,}, other={n_other:,})",
                        flush=True,
                    )
                if not line or line[0] == "#":
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9:
                    continue
                chrom, _src, ftype, start_s, end_s, _score, strand, _phase, attrs_s = cols[:9]
                if strand not in ("+", "-"):
                    continue
                try:
                    start, end = int(start_s), int(end_s)
                except ValueError:
                    continue
                if end < start:
                    start, end = end, start
                key = (chrom, strand)

                if ftype in EXONIC_TYPES:
                    self.exonic[key].append((start, end))
                    n_exonic += 1
                    continue

                if ftype == "gene":
                    attrs = parse_attrs(attrs_s)
                    biotype = (
                        attrs.get("biotype")
                        or attrs.get("gene_biotype")
                        or attrs.get("gbkey")
                        or ""
                    ).lower()
                    label = gene_label(attrs)
                    if biotype in OTHER_BIOTYPES or (
                        biotype and biotype not in CODING_BIOTYPES and "pseudo" in biotype
                    ):
                        self.other[key].append((start, end, biotype or "other", label))
                        n_other += 1
                    elif not biotype or biotype in CODING_BIOTYPES:
                        self.genes[key].append((start, end, label))
                        n_gene += 1
                    else:
                        # Non-coding gene biotype (tRNA gene, etc.)
                        self.other[key].append((start, end, biotype, label))
                        n_other += 1
                    continue

                if ftype in OTHER_TYPES:
                    if "miRNA" in ftype or "mirna" in ftype.lower():
                        continue
                    attrs = parse_attrs(attrs_s)
                    self.other[key].append((start, end, ftype, gene_label(attrs)))
                    n_other += 1

        for key in list(self.genes):
            self.genes[key].sort(key=lambda x: x[0])
        for key in list(self.exonic):
            self.exonic[key] = _merge_intervals(self.exonic[key])
        for key in list(self.other):
            self.other[key].sort(key=lambda x: x[0])

        for key, recs in self.genes.items():
            chrom, _strand = key
            self.genes_by_chrom[chrom].extend(recs)
        for chrom in self.genes_by_chrom:
            self.genes_by_chrom[chrom].sort(key=lambda x: x[0])

        print(
            f"GFF loaded: lines={n_lines:,} genes={n_gene:,} "
            f"CDS/UTR(merged keys)={sum(len(v) for v in self.exonic.values()):,} "
            f"other={n_other:,}",
            flush=True,
        )

    @staticmethod
    def _overlap_hits(intervals, start: int, end: int):
        """intervals sorted by start: (start, end, …)."""
        if not intervals:
            return []
        starts = [iv[0] for iv in intervals]
        i = bisect.bisect_right(starts, end)
        hits = []
        for j in range(i):
            iv = intervals[j]
            if iv[1] >= start:
                hits.append(iv)
        return hits

    def annotate_row(self, chrom, start, end, strand) -> Dict[str, str]:
        empty = {c: "NA" for c in GENE_COLS}
        empty["Other_gene_overlap"] = "no"
        if pd.isna(chrom) or pd.isna(start) or pd.isna(end) or pd.isna(strand):
            empty["miRNA_type"] = "intergenic"
            return empty
        chrom = str(chrom)
        strand = str(strand)
        try:
            start, end = int(start), int(end)
        except (TypeError, ValueError):
            empty["miRNA_type"] = "intergenic"
            return empty
        if end < start:
            start, end = end, start

        key = (chrom, strand)
        hosts = self._overlap_hits(self.genes.get(key, []), start, end)
        if hosts:
            hosts.sort(key=lambda g: min(end, g[1]) - max(start, g[0]) + 1, reverse=True)
            host = hosts[0]
            exonic_hit = bool(self._overlap_hits(self.exonic.get(key, []), start, end))
            result = {
                "miRNA_type": "exonic" if exonic_hit else "intronic",
                "Host_gene": host[2],
                "Upstream_gene": "NA",
                "Downstream_gene": "NA",
            }
        else:
            result = {
                "miRNA_type": "intergenic",
                "Host_gene": "NA",
                "Upstream_gene": "NA",
                "Downstream_gene": "NA",
            }
            chrom_genes = self.genes_by_chrom.get(chrom, [])
            if chrom_genes:
                starts = [g[0] for g in chrom_genes]
                # nearest upstream: gene.end < start
                up = None
                for g in chrom_genes:
                    if g[1] < start:
                        up = g
                    else:
                        break
                if up is not None:
                    result["Upstream_gene"] = f"{up[2]}|{start - up[1]}"
                # nearest downstream: gene.start > end
                i = bisect.bisect_right(starts, end)
                if i < len(chrom_genes):
                    g = chrom_genes[i]
                    if g[0] > end:
                        result["Downstream_gene"] = f"{g[2]}|{g[0] - end}"

        other_hits = self._overlap_hits(self.other.get(key, []), start, end)
        if other_hits:
            result["Other_gene_overlap"] = "yes"
            result["Other_gene_type"] = "|".join(sorted({o[2] for o in other_hits}))
            result["Other_gene_ID"] = "|".join(o[3] for o in other_hits)
        else:
            result["Other_gene_overlap"] = "no"
            result["Other_gene_type"] = "NA"
            result["Other_gene_ID"] = "NA"
        return result


def discover_libraries(df: pd.DataFrame, preferred: List[str]) -> List[str]:
    found = []
    for lib in preferred:
        if f"{lib}_m" in df.columns:
            found.append(lib)
    if found:
        return found
    # Fallback: any *_m columns
    libs = []
    for col in df.columns:
        if col.endswith("_m") and not col.endswith("_rpm") and "sum" not in col:
            libs.append(col[:-2])
    return libs


def reorder_library_columns(df: pd.DataFrame, libs: List[str]) -> pd.DataFrame:
    """Move per-library count/ratio/rpm blocks into developmental order."""
    suffixes = [
        "_m",
        "_s",
        "_pre",
        "_m/pre_ratio",
        "_m_rpm",
        "_s_rpm",
        "_pre_rpm",
    ]
    ordered_extra = []
    for suf in suffixes:
        for lib in libs:
            col = f"{lib}{suf}"
            if col in df.columns:
                ordered_extra.append(col)
    remaining = [c for c in df.columns if c not in ordered_extra]
    # Insert library blocks after core locus columns when present
    anchor = None
    for cand in ("Description_mirgenedb", "Description_mirbase", "Strand", "End", "Start", "Chr"):
        if cand in remaining:
            anchor = cand
            break
    if anchor is None:
        return df[remaining + ordered_extra]
    idx = remaining.index(anchor) + 1
    new_cols = remaining[:idx] + ordered_extra + [c for c in remaining[idx:] if c not in ordered_extra]
    # Deduplicate while preserving order
    seen = set()
    final = []
    for c in new_cols:
        if c not in seen:
            seen.add(c)
            final.append(c)
    return df[final]


def fold_has_paren_after_close(fold) -> bool:
    if fold is None or (isinstance(fold, float) and np.isnan(fold)):
        return False
    s = str(fold)
    if s in ("-1", "-1.0"):
        return False
    seen_close = False
    for ch in s:
        if ch == ")":
            seen_close = True
        elif ch == "(" and seen_close:
            return True
    return False


def is_artificial_row(row: pd.Series, max_gap: int = MAX_ARTIFICIAL_GAP) -> bool:
    """Mature/star not a coherent single hairpin locus (Oscar artificial assembly)."""
    def _i(key):
        v = row.get(key, np.nan)
        try:
            return int(v)
        except (TypeError, ValueError):
            return None

    hs, he = _i("Start_hairpin_ziv"), _i("End_hairpin_ziv")
    ms, me = _i("Start_mature_ziv"), _i("End_mature_ziv")
    ss, se = _i("Start_star_ziv"), _i("End_star_ziv")
    if None in (hs, he, ms, me, ss, se):
        # Fall back to table Chr/Start/End only — cannot judge artificial.
        return False
    if he < hs:
        hs, he = he, hs
    # Both arms must lie inside the hairpin interval.
    for a, b in ((ms, me), (ss, se)):
        lo, hi = (a, b) if a <= b else (b, a)
        if lo < hs or hi > he:
            return True
    # Gap between mature and star (inner edges) too large → two nearby loci.
    m_lo, m_hi = (ms, me) if ms <= me else (me, ms)
    s_lo, s_hi = (ss, se) if ss <= se else (se, ss)
    if m_hi < s_lo:
        gap = s_lo - m_hi - 1
    elif s_hi < m_lo:
        gap = m_lo - s_hi - 1
    else:
        gap = 0  # overlapping arms — odd but not "two loci"
    if gap > max_gap:
        return True
    return False


def apply_filters(
    df: pd.DataFrame, libs: List[str], max_artificial_gap: int = MAX_ARTIFICIAL_GAP
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    n = len(df)
    filter_type = pd.Series([pd.NA] * n, dtype="object")
    remaining = pd.Series([True] * n)
    drops = {}

    m_cols = [f"{lib}_m" for lib in libs]
    s_cols = [f"{lib}_s" for lib in libs]
    pre_cols = [f"{lib}_pre" for lib in libs]

    # 0 Star0
    if s_cols and all(c in df.columns for c in s_cols):
        star_mat = df[s_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
        hit = remaining & (star_mat.sum(axis=1) == 0)
    else:
        hit = remaining & False
    drops["Star0"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "Star0")
    remaining = remaining & ~hit

    # 1 No_structure
    fold = df["Fold_ziv"] if "Fold_ziv" in df.columns else pd.Series([np.nan] * n)
    fold_num = pd.to_numeric(fold, errors="coerce")
    hit = remaining & ((fold_num == -1) | (fold.astype(str).isin(["-1", "-1.0"])))
    drops["No_structure"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "No_structure")
    remaining = remaining & ~hit

    # 2 Mature_bp
    if "Mature_BP_ratio_ziv" in df.columns:
        bp = pd.to_numeric(df["Mature_BP_ratio_ziv"], errors="coerce")
        hit = remaining & (bp < 0.5) & (bp != -1)
    else:
        hit = remaining & False
    drops["Mature_bp"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "Mature_bp")
    remaining = remaining & ~hit

    # 3 No_hairpin
    hit = remaining & fold.map(fold_has_paren_after_close)
    drops["No_hairpin"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "No_hairpin")
    remaining = remaining & ~hit

    # 4 artificial
    hit = remaining & df.apply(
        lambda r: is_artificial_row(r, max_gap=max_artificial_gap), axis=1
    )
    drops["artificial"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "artificial")
    remaining = remaining & ~hit

    # 5 In-cluster-ratio: (m+s)/pre < 0.5 in every library (with pre>0);
    #    or all pre==0.
    if m_cols and s_cols and pre_cols and all(
        c in df.columns for c in m_cols + s_cols + pre_cols
    ):
        m = df[m_cols].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy()
        s = df[s_cols].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy()
        pre = df[pre_cols].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(pre > 0, (m + s) / pre, np.nan)
        # Fail if no library has ratio >= 0.5
        good = np.nanmax(np.where(np.isnan(ratio), -np.inf, ratio), axis=1) >= 0.5
        all_pre_zero = (pre <= 0).all(axis=1)
        hit_arr = (~good) | all_pre_zero
        hit = remaining & pd.Series(hit_arr, index=df.index)
    else:
        hit = remaining & False
    drops["In-cluster-ratio"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "In-cluster-ratio")
    remaining = remaining & ~hit

    # 6 Read-count-total
    if "sum_FC_m" in df.columns and "sum_FC_s" in df.columns:
        sm = pd.to_numeric(df["sum_FC_m"], errors="coerce").fillna(0)
        ss = pd.to_numeric(df["sum_FC_s"], errors="coerce").fillna(0)
        hit = remaining & ((sm < 1) | (ss < 1))
    else:
        hit = remaining & False
    drops["Read-count-total"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "Read-count-total")
    remaining = remaining & ~hit

    # 7 Read-count-each
    if m_cols and all(c in df.columns for c in m_cols):
        mm = df[m_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
        hit = remaining & (mm.max(axis=1) < 1)
    else:
        hit = remaining & False
    drops["Read-count-each"] = int(hit.sum())
    filter_type = filter_type.where(~hit, "Read-count-each")
    remaining = remaining & ~hit

    out = df.copy()
    out["filter-type"] = filter_type
    return out, drops


def load_input(path: str, sheet: str) -> pd.DataFrame:
    if path.lower().endswith(".csv"):
        return pd.read_csv(path)
    return pd.read_excel(path, sheet_name=sheet)


def annotate_dataframe(df: pd.DataFrame, annotator: Optional[GenomeAnnotator]) -> pd.DataFrame:
    if annotator is None:
        ann_df = pd.DataFrame(
            {
                "miRNA_type": ["intergenic"] * len(df),
                "Host_gene": ["NA"] * len(df),
                "Upstream_gene": ["NA"] * len(df),
                "Downstream_gene": ["NA"] * len(df),
                "Other_gene_overlap": ["no"] * len(df),
                "Other_gene_type": ["NA"] * len(df),
                "Other_gene_ID": ["NA"] * len(df),
            },
            index=df.index,
        )
    else:
        rows = []
        n = len(df)
        for i, (_, row) in enumerate(df.iterrows(), start=1):
            if i == 1 or i % 50 == 0 or i == n:
                print(f"  annotating candidates {i}/{n}", flush=True)
            rows.append(
                annotator.annotate_row(
                    row.get("Chr", row.get("Chr_ziv")),
                    row.get("Start", row.get("Start_hairpin_ziv")),
                    row.get("End", row.get("End_hairpin_ziv")),
                    row.get("Strand", row.get("Strand_ziv")),
                )
            )
        ann_df = pd.DataFrame(rows, index=df.index)
    drop_cols = [c for c in GENE_COLS if c in df.columns]
    base = df.drop(columns=drop_cols) if drop_cols else df
    return pd.concat([base, ann_df[GENE_COLS]], axis=1)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Phase 12: genome context + Oscar primary filters → final_candidates_v2.xlsx"
    )
    parser.add_argument("-s", "--species", required=True, help="Species or Species_newGenome")
    parser.add_argument("--variant", help='e.g. "new_genome"')
    parser.add_argument("--base-path", dest="base_path", help="Charles_seq base path")
    parser.add_argument("--input", help="Override Ziv xlsx/csv path")
    parser.add_argument("--sheetname", default=PHASE12_INPUT_SHEET, help="Input sheet name")
    parser.add_argument("--annotation-gff", help="Override genome annotation GFF3")
    parser.add_argument("--output", help="Override output xlsx path")
    parser.add_argument(
        "--max-artificial-gap",
        type=int,
        default=MAX_ARTIFICIAL_GAP,
        help="Max mature–star genomic gap (nt) before artificial filter",
    )
    args = parser.parse_args(argv)

    cfg = get_species_config(args.species, args.base_path, variant=args.variant)
    if not cfg.get("phase12_enabled", False):
        print(
            f"ERROR: Phase 12 is for nematodes only; species={cfg['species']} is disabled.",
            file=sys.stderr,
        )
        return 1
    if cfg.get("variant") != "new_genome":
        print(
            "ERROR: Phase 12 runs only on _newGenome tracks (old genomes have no annotation GFF).",
            file=sys.stderr,
        )
        return 1
    if not cfg.get("annotation_gff"):
        print(
            "ERROR: annotation_gff is not set for this track in pipeline_config.py.",
            file=sys.stderr,
        )
        return 1

    input_path = args.input or cfg["ziv_xlsx"]
    if not os.path.isfile(input_path):
        print(f"ERROR: input not found: {input_path}", file=sys.stderr)
        return 1

    print(f"Loading {input_path} sheet={args.sheetname!r}")
    df = load_input(input_path, args.sheetname)
    print(f"Rows in: {len(df)}")

    libs = discover_libraries(df, cfg.get("dev_libraries", cfg["libraries"]))
    print(f"Libraries (dev order): {','.join(libs)}")
    df = reorder_library_columns(df, libs)

    gff = args.annotation_gff or cfg.get("annotation_gff")
    annotator = None
    if gff and os.path.isfile(gff):
        print(f"Annotation GFF: {gff}")
        annotator = GenomeAnnotator(gff)
    else:
        print(
            f"WARNING: annotation GFF missing ({gff!r}); gene columns set to NA.",
            file=sys.stderr,
        )

    df = annotate_dataframe(df, annotator)

    df, drops = apply_filters(df, libs, max_artificial_gap=args.max_artificial_gap)

    kept = df["filter-type"].isna()
    filtered = df.loc[kept].copy()

    print("Sequential drops (Oscar-style; excluded earlier not recounted):")
    total_in = len(df)
    print(f"  Total input: {total_in}")
    for name, _ in FILTER_ORDER:
        print(f"  {name}: {drops.get(name, 0)}")
    print(f"  Total dropped: {int((~kept).sum())}")
    print(f"  Filtered (kept): {len(filtered)}")

    out_path = args.output or cfg["phase12_xlsx"]
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name=PHASE12_INPUT_SHEET, index=False)
        filtered.to_excel(writer, sheet_name=PHASE12_FILTERED_SHEET, index=False)
    print(f"Wrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
